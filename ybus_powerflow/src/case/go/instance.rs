//! A whole GO Challenge 1 instance: the four files read, converted and resolved together, from
//! their paths or from a scenario folder, through its network folder's `inputfiles.ini`.

use std::collections::HashMap;
use std::fs;
use std::path::{Component, Path, PathBuf};

use super::convert::first_seen;
use super::text;
use super::{Contingencies, GoFile, GoKeys, RawCase, RawCosts, RawParticipation};
use crate::case::{decode, Case};
use crate::opf::batch::OpfOutage;
use crate::powerflow_error::PowerflowError;

/// A GO Challenge 1 instance (formulation, Appendix A), read and checked: the network as read,
/// the [`Case`] with each generator's cost, the keys to its rows, the participation factors
/// and the contingencies, each mapped onto its outage.
///
/// Everything lines up by case row: generator `k`'s cost is `case.gencost[k]` and its
/// participation factor `participation_factors[k]`, and bus row `i` is `raw.buses[i]`. The
/// outages are in the contingencies' order, so `outages[c]` is `contingencies.contingencies[c]`'s.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct GoInstance {
    /// `case.raw` as read: what `Case` doesn't hold, such as the contingency voltage limits,
    /// is here.
    pub raw: RawCase,
    /// The network by [`RawCase::to_case`], with `gencost` set to the costs of `case.rop`,
    /// by [`RawCosts::to_gencost`]. Its limits are the base case's; see
    /// [`GoInstance::contingency_case`] for the contingencies'.
    pub case: Case,
    /// The case rows of the files' identifiers.
    pub keys: GoKeys,
    /// Each generator's participation factor from `case.inl`, by
    /// [`RawParticipation::to_factors`], in case generator order.
    pub participation_factors: Vec<f64>,
    /// The contingencies of `case.con`, in file order.
    pub contingencies: Contingencies,
    /// Each contingency's outage, by [`Contingencies::to_outages`], in the same order, for
    /// [`ac_opf_outages`](crate::opf::batch::ac_opf_outages) and
    /// [`dc_opf_outages`](crate::opf::batch::dc_opf_outages) on
    /// [`GoInstance::contingency_case`].
    pub outages: Vec<OpfOutage>,
}

/// The `[INPUTS]` keys of `inputfiles.ini`, with the file each names.
const INPUTS: [(&str, GoFile); 4] = [
    ("RAW", GoFile::Raw),
    ("ROP", GoFile::Rop),
    ("INL", GoFile::Inl),
    ("CON", GoFile::Con),
];

fn error(line: usize, message: impl Into<String>) -> PowerflowError {
    text::error(GoFile::InputFiles, line, message)
}

impl GoInstance {
    /// Reads the instance whose four files are at the paths given, and checks that they fit
    /// together: `case.raw` by [`RawCase::from_path`] and [`RawCase::to_case`], `case.rop` by
    /// [`RawCosts::from_path`] and [`RawCosts::to_gencost`], `case.inl` by
    /// [`RawParticipation::from_path`] and [`RawParticipation::to_factors`], and `case.con` by
    /// [`Contingencies::from_path`] and [`Contingencies::to_outages`]. The case with its costs
    /// is checked again by [`Case::validate`].
    ///
    /// Returns `PowerflowError::NoCaseFile` for a file that can't be read, and whatever those
    /// functions return for one that doesn't read or doesn't fit, a `PowerflowError::GoParse`
    /// naming the file and the line.
    pub fn from_paths(
        raw: impl AsRef<Path>,
        rop: impl AsRef<Path>,
        inl: impl AsRef<Path>,
        con: impl AsRef<Path>,
    ) -> Result<GoInstance, PowerflowError> {
        let raw = RawCase::from_path(raw)?;
        let (mut case, keys) = raw.to_case()?;
        let gencost = RawCosts::from_path(rop)?.to_gencost(&keys)?;
        let participation_factors = RawParticipation::from_path(inl)?.to_factors(&keys)?;
        let contingencies = Contingencies::from_path(con)?;
        let outages = contingencies.to_outages(&keys)?;
        case.gencost = Some(gencost);
        case.validate()?;
        Ok(GoInstance {
            raw,
            case,
            keys,
            participation_factors,
            contingencies,
            outages,
        })
    }

    /// Reads the instance of a scenario folder, such as `Network_01O-10/scenario_1`, as the
    /// GO datasets lay them out: its network folder, the folder above, holds an
    /// `inputfiles.ini` saying which of the four files are the scenario's own, in its folder,
    /// and which the network's scenarios share, in the network folder. Then it's
    /// [`GoInstance::from_paths`].
    ///
    /// **`inputfiles.ini`** is read much as Python's `configparser` reads it by default, with
    /// `=` the only separator. Its `[INPUTS]` section maps each of `RAW`, `ROP`, `INL` and
    /// `CON` to `x`, the scenario folder, or `.`, the network folder; in the datasets, Network
    /// 10's scenarios each have their own `case.rop` and `case.inl`, and the other networks'
    /// share them. Keys are matched in any case, blanks around keys and values are ignored,
    /// and so are blank lines, lines starting with `#` or `;`, other sections and other keys.
    /// Files it doesn't name, such as a stray `case.raw3`, aren't read.
    ///
    /// The network folder is `scenario`'s parent, or `scenario/..` when its last component
    /// isn't a folder name, as for `.`.
    ///
    /// Returns `PowerflowError::NoCaseFile` if `inputfiles.ini` can't be read, and
    /// `PowerflowError::GoParse` naming [`GoFile::InputFiles`] and the line for:
    /// - a line before the first section header, or in `[INPUTS]` without an `=`
    /// - a second `[INPUTS]` section, or a key repeated in it
    /// - a value other than `x` or `.`
    /// - one of the four keys missing, or the section itself, at the file's last line
    ///
    /// Then whatever [`GoInstance::from_paths`] returns.
    pub fn from_scenario_dir(scenario: impl AsRef<Path>) -> Result<GoInstance, PowerflowError> {
        let scenario = scenario.as_ref();
        let network = match scenario.components().next_back() {
            Some(Component::Normal(_)) => scenario
                .parent()
                .map_or_else(PathBuf::new, Path::to_path_buf),
            _ => scenario.join(".."),
        };
        let ini = network.join("inputfiles.ini");
        let bytes = fs::read(&ini).map_err(|err| PowerflowError::NoCaseFile {
            bad_path: ini.clone(),
            reason: err.to_string(),
        })?;
        let [raw, rop, inl, con] = input_folders(&decode(&bytes))?.map(|own| {
            if own {
                scenario.to_path_buf()
            } else {
                network.clone()
            }
        });
        GoInstance::from_paths(
            raw.join(GoFile::Raw.name()),
            rop.join(GoFile::Rop.name()),
            inl.join(GoFile::Inl.name()),
            con.join(GoFile::Con.name()),
        )
    }

    /// The case for the contingencies, as C.3 and C.6 set their limits: [`GoInstance::case`]
    /// with each branch's `rate_a_mva` set to its `rate_c_mva` (RATEC, or a transformer's
    /// RATC1), and each bus's `vmax_pu` and `vmin_pu` set to its EVHI and EVLO. Run the
    /// [`outages`](GoInstance::outages) on it, through
    /// [`ac_opf_outages`](crate::opf::batch::ac_opf_outages) or
    /// [`dc_opf_outages`](crate::opf::batch::dc_opf_outages), to apply them.
    ///
    /// The ratings stay in MVA, as `Case`'s are. Challenge 1 limits a line's current, at R·v
    /// at each end, so its lines are rated by current
    /// ([`RatingKind::Current`](crate::case::RatingKind::Current)), which the AC OPF limits
    /// so.
    pub fn contingency_case(&self) -> Case {
        let mut case = self.case.clone();
        for branch in &mut case.branch {
            branch.rate_a_mva = branch.rate_c_mva;
        }
        for (bus, raw) in case.bus.iter_mut().zip(&self.raw.buses) {
            bus.vmax_pu = raw.evhi_pu;
            bus.vmin_pu = raw.evlo_pu;
        }
        case
    }
}

/// Reads `inputfiles.ini`'s text: for `RAW`, `ROP`, `INL` and `CON`, in that order, whether the
/// file is the scenario's own (`x`) rather than the network's (`.`).
fn input_folders(text: &str) -> Result<[bool; 4], PowerflowError> {
    let mut own: [Option<bool>; 4] = [None; 4];
    let mut seen = HashMap::new();
    let mut inputs_line = None;
    let mut in_inputs = false;
    let mut in_section = false;
    let mut last = 0;
    for (number, line) in text::lines(text) {
        last = number;
        let line = line.trim();
        if line.is_empty() || line.starts_with('#') || line.starts_with(';') {
            continue;
        }
        if let Some(name) = line
            .strip_prefix('[')
            .and_then(|rest| rest.strip_suffix(']'))
        {
            in_section = true;
            in_inputs = name == "INPUTS";
            if in_inputs {
                if let Some(first) = inputs_line {
                    return Err(error(
                        number,
                        format!("a second [INPUTS] section; the first is on line {first}"),
                    ));
                }
                inputs_line = Some(number);
            }
            continue;
        }
        if !in_section {
            return Err(error(
                number,
                format!("expected a section header, such as [INPUTS], not {line:?}"),
            ));
        }
        if !in_inputs {
            continue;
        }
        let Some((key, value)) = line.split_once('=') else {
            return Err(error(
                number,
                format!("expected KEY=VALUE in [INPUTS], not {line:?}"),
            ));
        };
        let key = key.trim().to_ascii_uppercase();
        let value = value.trim();
        first_seen(&mut seen, key.clone(), number)
            .map_err(|first| error(number, format!("{key} is already on line {first}")))?;
        let Some(index) = INPUTS.iter().position(|&(name, _)| name == key) else {
            continue;
        };
        own[index] = Some(match value {
            "x" => true,
            "." => false,
            _ => {
                return Err(error(
                    number,
                    format!(
                        "{key} is {value:?}, and must be x, for the scenario's own {}, or ., for \
                         the network's",
                        INPUTS[index].1
                    ),
                ))
            }
        });
    }
    if inputs_line.is_none() {
        return Err(error(
            last.max(1),
            "the file has no [INPUTS] section, which says where the instance's files are",
        ));
    }
    let mut folders = [false; 4];
    for (index, value) in own.into_iter().enumerate() {
        let (key, file) = INPUTS[index];
        folders[index] = value.ok_or_else(|| {
            error(
                last.max(1),
                format!("[INPUTS] has no {key}, which says where {file} is"),
            )
        })?;
    }
    Ok(folders)
}
