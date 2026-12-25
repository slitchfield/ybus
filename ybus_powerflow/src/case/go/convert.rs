//! Converting a [`RawCase`] into a [`Case`], by the formulation's Appendix C, with the keys that
//! map the GO files' element identifiers to its rows.

use std::collections::hash_map::Entry;
use std::collections::HashMap;

use super::raw::{RawCase, RawTransformer};
use super::text;
use super::GoFile;
use crate::case::{Branch, Bus, Case, Gen, RatingKind, SwitchedShunt};
use crate::powerflow_error::PowerflowError;

fn error(line: usize, message: impl Into<String>) -> PowerflowError {
    text::error(GoFile::Raw, line, message)
}

/// The rows of a [`Case`] converted by [`RawCase::to_case`], by the identifiers the GO files
/// use for its elements: the contingencies of `case.con`, the costs of `case.rop` and the
/// participation factors of `case.inl` name them this way.
///
/// IDs and circuits are looked up as `case.raw` gives them once trimmed, such as `"1"` for
/// `'1 '`.
#[derive(Clone, Debug, PartialEq)]
pub struct GoKeys {
    buses: HashMap<usize, usize>,
    generators: HashMap<(usize, String), usize>,
    branches: HashMap<(usize, usize, String), usize>,
}

impl GoKeys {
    /// The case bus row of bus I, `bus`.
    pub fn bus_row(&self, bus: usize) -> Option<usize> {
        self.buses.get(&bus).copied()
    }

    /// The case generator row of the generator with ID `id` at bus `bus`.
    pub fn generator_row(&self, bus: usize, id: &str) -> Option<usize> {
        self.generators.get(&(bus, id.to_string())).copied()
    }

    /// The case branch row of the line or transformer from bus `from` (I) to bus `to` (J) with
    /// circuit `circuit`. The direction counts, as `case.con` names branches in `case.raw`'s
    /// order: the branch isn't found from `to` to `from`, and no other branch can be, since
    /// [`RawCase::to_case`] refuses a branch repeated in the other direction.
    pub fn branch_row(&self, from: usize, to: usize, circuit: &str) -> Option<usize> {
        self.branches.get(&(from, to, circuit.to_string())).copied()
    }

    /// Each generator's bus and ID, by case generator row: the other readers name a generator
    /// with these in their errors.
    pub(super) fn generator_keys(&self) -> Vec<(usize, &str)> {
        // to_case gives every generator a row of its own, so each row is set once
        let mut keys = vec![(0, ""); self.generators.len()];
        for ((bus, id), &row) in &self.generators {
            keys[row] = (*bus, id.as_str());
        }
        keys
    }
}

/// Inserts `key`, first seen on `line`, into `seen`, or returns the line it was first seen on.
pub(super) fn first_seen<K: std::hash::Hash + Eq>(
    seen: &mut HashMap<K, usize>,
    key: K,
    line: usize,
) -> Result<(), usize> {
    match seen.entry(key) {
        Entry::Occupied(entry) => Err(*entry.get()),
        Entry::Vacant(entry) => {
            entry.insert(line);
            Ok(())
        }
    }
}

impl RawCase {
    /// Converts the network into a validated [`Case`], as the formulation's Appendix C reads it,
    /// with the [`GoKeys`] that find its rows from the GO files' identifiers.
    ///
    /// **Rows.** Case bus row `i` is `buses[i]` and generator row `k` is `generators[k]`. The
    /// branch rows are the lines in order, then the transformers, so `lines.len() + t` is
    /// `transformers[t]`. What `Case` doesn't hold lines up with these rows: the contingency
    /// voltage limits [`RawBus::evhi_pu`](super::RawBus::evhi_pu) and
    /// [`evlo_pu`](super::RawBus::evlo_pu), for example.
    ///
    /// **Buses.** IDE is the bus type, copied: a PV bus with no generator in service is solved
    /// as PQ, as MATPOWER does. VM and VA are copied, and NVHI and NVLO are the voltage limits.
    /// The in-service loads at a bus sum into its demand, and its in-service fixed shunts (GL,
    /// BL) into its shunt.
    ///
    /// **Switched shunts** are kept apart, in [`Case::switched_shunt`], in file order: the bus,
    /// STAT, BINIT as the setting (as given, even outside its range), and C.9's range
    /// ([`RawSwitchedShunt::susceptance_range_mvar`](super::RawSwitchedShunt::susceptance_range_mvar)).
    ///
    /// **Generators.** PG, QG, MBASE and STAT are copied, QT and QB are the reactive limits and
    /// PT and PB the real ones. The voltage setpoint is the bus's VM, since Challenge 1 doesn't
    /// use VS. The capability curve, ramp and participation columns are 0.
    ///
    /// **Branches.** A line's R, X and B are copied, and RATEA, RATEB and RATEC are its ratings.
    /// Its line-end shunts GI, BI, GJ and BJ are ignored, as C.7 says. A transformer is a branch
    /// from I to J with resistance R1-2, reactance X1-2, no charging, tap WINDV1/WINDV2, phase
    /// shift ANG1, and MAG1 and MAG2 as its magnetizing admittance (C.8), rated RATA1, RATB1 and
    /// RATC1. Every branch's angle limits are ±360°, which MATPOWER reads as none.
    ///
    /// **The rest.** `busnames` is `Some` when a bus has a name, and `gencost` is `None`.
    ///
    /// Returns `PowerflowError::GoParse`, naming `case.raw` and the record's line, for:
    /// - a bus number used twice
    /// - a record at a bus that doesn't exist
    /// - two loads, fixed shunts or generators with the same ID at one bus
    /// - two branches, lines or transformers, with the same I, J and CKT, in either direction,
    ///   since PSS/E names one branch by both
    /// - a second switched shunt at a bus
    /// - a transformer with CW or CM other than 1, or with CZ other than 1, except for a CZ of
    ///   2 that means the same: SBASE1-2 equal to SBASE, and NOMV1 and NOMV2 each 0 or their
    ///   bus's BASKV
    /// - a transformer with a WINDV1 or WINDV2 that isn't positive, for which the ratio
    ///   WINDV1/WINDV2 means nothing
    ///
    /// Then the case is checked by [`Case::validate`].
    pub fn to_case(&self) -> Result<(Case, GoKeys), PowerflowError> {
        let mut bus_lines = HashMap::with_capacity(self.buses.len());
        for raw in &self.buses {
            first_seen(&mut bus_lines, raw.bus_label, raw.source_line).map_err(|first| {
                error(
                    raw.source_line,
                    format!("bus {} is already on line {first}", raw.bus_label),
                )
            })?;
        }
        let buses: HashMap<usize, usize> = self
            .buses
            .iter()
            .enumerate()
            .map(|(row, raw)| (raw.bus_label, row))
            .collect();
        let row_of = |what: &str, line: usize, label: usize| {
            buses.get(&label).copied().ok_or_else(|| {
                error(
                    line,
                    format!("{what} is at bus {label}, which doesn't exist"),
                )
            })
        };

        let mut bus: Vec<Bus> = self
            .buses
            .iter()
            .map(|raw| Bus {
                bus_label: raw.bus_label,
                bus_type: raw.bus_type,
                pd_mw: 0.0,
                qd_mvar: 0.0,
                gs_mw: 0.0,
                bs_mvar: 0.0,
                area: raw.area,
                vm_pu: raw.vm_pu,
                va_deg: raw.va_deg,
                base_kv: raw.base_kv,
                zone: raw.zone,
                vmax_pu: raw.nvhi_pu,
                vmin_pu: raw.nvlo_pu,
            })
            .collect();

        let mut seen = HashMap::with_capacity(self.loads.len());
        for load in &self.loads {
            let row = row_of("a load", load.source_line, load.bus_label)?;
            first_seen(&mut seen, (load.bus_label, &load.id), load.source_line).map_err(
                |first| {
                    error(
                        load.source_line,
                        format!(
                            "bus {} has a load with ID '{}' already, on line {first}",
                            load.bus_label, load.id
                        ),
                    )
                },
            )?;
            if load.status {
                bus[row].pd_mw += load.pl_mw;
                bus[row].qd_mvar += load.ql_mvar;
            }
        }

        let mut seen = HashMap::with_capacity(self.fixed_shunts.len());
        for shunt in &self.fixed_shunts {
            let row = row_of("a fixed shunt", shunt.source_line, shunt.bus_label)?;
            first_seen(&mut seen, (shunt.bus_label, &shunt.id), shunt.source_line).map_err(
                |first| {
                    error(
                        shunt.source_line,
                        format!(
                            "bus {} has a fixed shunt with ID '{}' already, on line {first}",
                            shunt.bus_label, shunt.id
                        ),
                    )
                },
            )?;
            if shunt.status {
                bus[row].gs_mw += shunt.gl_mw;
                bus[row].bs_mvar += shunt.bl_mvar;
            }
        }

        let mut seen = HashMap::with_capacity(self.switched_shunts.len());
        let mut switched_shunt = Vec::with_capacity(self.switched_shunts.len());
        for shunt in &self.switched_shunts {
            row_of("a switched shunt", shunt.source_line, shunt.bus_label)?;
            first_seen(&mut seen, shunt.bus_label, shunt.source_line).map_err(|first| {
                error(
                    shunt.source_line,
                    format!(
                        "bus {} has a switched shunt already, on line {first}",
                        shunt.bus_label
                    ),
                )
            })?;
            let (bmin_mvar, bmax_mvar) = shunt.susceptance_range_mvar();
            switched_shunt.push(SwitchedShunt {
                bus_label: shunt.bus_label,
                status: shunt.status,
                bs_mvar: shunt.binit_mvar,
                bmin_mvar,
                bmax_mvar,
            });
        }

        let mut generators = HashMap::with_capacity(self.generators.len());
        let mut seen = HashMap::with_capacity(self.generators.len());
        let mut generator = Vec::with_capacity(self.generators.len());
        for (index, raw) in self.generators.iter().enumerate() {
            let row = row_of("a generator", raw.source_line, raw.bus_label)?;
            first_seen(&mut seen, (raw.bus_label, &raw.id), raw.source_line).map_err(|first| {
                error(
                    raw.source_line,
                    format!(
                        "bus {} has a generator with ID '{}' already, on line {first}",
                        raw.bus_label, raw.id
                    ),
                )
            })?;
            generators.insert((raw.bus_label, raw.id.clone()), index);
            generator.push(Gen {
                bus_label: raw.bus_label,
                pg_mw: raw.pg_mw,
                qg_mvar: raw.qg_mvar,
                qmax_mvar: raw.qt_mvar,
                qmin_mvar: raw.qb_mvar,
                vg_pu: self.buses[row].vm_pu,
                mbase_mva: raw.mbase_mva,
                status: raw.status,
                pmax_mw: raw.pt_mw,
                pmin_mw: raw.pb_mw,
                pc1_mw: 0.0,
                pc2_mw: 0.0,
                qc1min_mvar: 0.0,
                qc1max_mvar: 0.0,
                qc2min_mvar: 0.0,
                qc2max_mvar: 0.0,
                ramp_agc_mw_per_min: 0.0,
                ramp_10_mw: 0.0,
                ramp_30_mw: 0.0,
                ramp_q_mvar_per_min: 0.0,
                apf: 0.0,
            });
        }

        let branch_count = self.lines.len() + self.transformers.len();
        let mut branches = HashMap::with_capacity(branch_count);
        let mut seen = HashMap::with_capacity(branch_count);
        let mut branch = Vec::with_capacity(branch_count);
        let ends = self
            .lines
            .iter()
            .map(|line| {
                (
                    line.source_line,
                    line.from_label,
                    line.to_label,
                    &line.circuit,
                )
            })
            .chain(self.transformers.iter().map(|transformer| {
                (
                    transformer.source_line,
                    transformer.from_label,
                    transformer.to_label,
                    &transformer.circuit,
                )
            }));
        for (index, (line, from, to, circuit)) in ends.enumerate() {
            let what = if index < self.lines.len() {
                "a line"
            } else {
                "a transformer"
            };
            row_of(what, line, from)?;
            row_of(what, line, to)?;
            // PSS/E names a branch by (I, J, CKT) in either order
            if let Some(first) = seen.get(&(to, from, circuit)).filter(|_| from != to) {
                return Err(error(
                    line,
                    format!(
                        "a branch from bus {from} to bus {to} with circuit '{circuit}' is \
                         already on line {first}, written from bus {to} to bus {from}"
                    ),
                ));
            }
            first_seen(&mut seen, (from, to, circuit), line).map_err(|first| {
                error(
                    line,
                    format!(
                        "a branch from bus {from} to bus {to} with circuit '{circuit}' is \
                         already on line {first}"
                    ),
                )
            })?;
            branches.insert((from, to, circuit.clone()), index);
        }
        for line in &self.lines {
            branch.push(Branch {
                from_label: line.from_label,
                to_label: line.to_label,
                r: line.r_pu,
                x: line.x_pu,
                b: line.b_pu,
                rate_a_mva: line.rate_a_mva,
                rate_b_mva: line.rate_b_mva,
                rate_c_mva: line.rate_c_mva,
                // Challenge 1 rates a line's current (its equations 52 and 54)
                rating_kind: RatingKind::Current,
                tap_ratio: 0.0,
                shift_deg: 0.0,
                status: line.status,
                angmin_deg: -360.0,
                angmax_deg: 360.0,
                g_mag: 0.0,
                b_mag: 0.0,
            });
        }
        for transformer in &self.transformers {
            self.check_transformer(transformer, &buses)?;
            branch.push(Branch {
                from_label: transformer.from_label,
                to_label: transformer.to_label,
                r: transformer.r12_pu,
                x: transformer.x12_pu,
                b: 0.0,
                rate_a_mva: transformer.rata1_mva,
                rate_b_mva: transformer.ratb1_mva,
                rate_c_mva: transformer.ratc1_mva,
                // and a transformer's apparent power (55 and 57)
                rating_kind: RatingKind::ApparentPower,
                tap_ratio: transformer.windv1 / transformer.windv2,
                shift_deg: transformer.ang1_deg,
                status: transformer.status,
                angmin_deg: -360.0,
                angmax_deg: 360.0,
                g_mag: transformer.mag1_pu,
                b_mag: transformer.mag2_pu,
            });
        }

        let busnames = self
            .buses
            .iter()
            .any(|raw| !raw.name.is_empty())
            .then(|| self.buses.iter().map(|raw| raw.name.clone()).collect());
        let case = Case {
            base_mva: self.sbase_mva,
            bus,
            generator,
            branch,
            gencost: None,
            busnames,
            switched_shunt,
        };
        case.validate()?;
        Ok((
            case,
            GoKeys {
                buses,
                generators,
                branches,
            },
        ))
    }

    /// Checks that `transformer`'s data means what C.8 reads it as: WINDV1 and WINDV2 positive,
    /// so that their ratio is one, and for the units, CW and CM 1, and CZ 1, or 2 where that's
    /// the same. `buses` maps bus labels to rows, and both of its buses exist.
    fn check_transformer(
        &self,
        transformer: &RawTransformer,
        buses: &HashMap<usize, usize>,
    ) -> Result<(), PowerflowError> {
        let line = transformer.source_line;
        // A tap of 0 would be read as a line's, and WINDV2 = 0 would give no ratio at all
        if !(transformer.windv1 > 0.0 && transformer.windv2 > 0.0) {
            return Err(error(
                line,
                format!(
                    "a transformer's WINDV1 is {} and WINDV2 is {}, and both must be positive \
                     for the ratio WINDV1/WINDV2",
                    transformer.windv1, transformer.windv2
                ),
            ));
        }
        if transformer.cw != 1 {
            return Err(error(
                line,
                format!(
                    "a transformer's CW is {}, and only 1 (ratios in p.u. of the bus base \
                     voltage) is read",
                    transformer.cw
                ),
            ));
        }
        if transformer.cm != 1 {
            return Err(error(
                line,
                format!(
                    "a transformer's CM is {}, and only 1 (admittance in p.u. on the system \
                     base) is read",
                    transformer.cm
                ),
            ));
        }
        match transformer.cz {
            1 => Ok(()),
            2 => {
                let base_kv = |label| self.buses[buses[&label]].base_kv;
                let nominal = |nomv: f64, label| nomv == 0.0 || nomv == base_kv(label);
                if transformer.sbase12_mva == self.sbase_mva
                    && nominal(transformer.nomv1_kv, transformer.from_label)
                    && nominal(transformer.nomv2_kv, transformer.to_label)
                {
                    Ok(())
                } else {
                    Err(error(
                        line,
                        format!(
                            "a transformer's CZ is 2, which is only read where it means the same \
                             as 1: SBASE1-2 {} equal to SBASE {}, and NOMV1 {} and NOMV2 {} \
                             each 0 or their bus's BASKV ({} and {})",
                            transformer.sbase12_mva,
                            self.sbase_mva,
                            transformer.nomv1_kv,
                            transformer.nomv2_kv,
                            base_kv(transformer.from_label),
                            base_kv(transformer.to_label)
                        ),
                    ))
                }
            }
            cz => Err(error(
                line,
                format!(
                    "a transformer's CZ is {cz}, and only 1 (impedance in p.u. on the system \
                     base), or 2 where it means the same, is read"
                ),
            )),
        }
    }
}
