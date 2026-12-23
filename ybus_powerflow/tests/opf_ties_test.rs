//! Identical generators in the optimal power flow (`ybus_powerflow::opf::ties`): finding them,
//! tying their outputs (the default) or not, warm starts across models whose groups differ, and
//! the tie analysis of a point.

use ybus_powerflow::case::{Case, GenCost};
use ybus_powerflow::opf::ac::{AcOpfModel, AcOpfOptions};
use ybus_powerflow::opf::batch::{ac_opf_outages, dc_opf_outages, BatchStart, OpfOutage};
use ybus_powerflow::opf::dc::{DcOpfModel, DcOpfOptions};
use ybus_powerflow::opf::ties::{identical_generators, marginal_ties, MarginalTies, OpfModel};
use ybus_powerflow::opf::{IdenticalGenerators, OpfStart};

/// Three identical units at bus 1 (rows 0 to 2; row 1 starts elsewhere and has another
/// `mbase`), with a cost of two segments, 8 then 12 $/MWh, and a dearer unit at bus 2 (row 3).
/// The load, 180 MW, puts each of the three at 60 MW, inside their second segment: a tie.
const TIES: &str = "function mpc = ties3
mpc.version = '2';
mpc.baseMVA = 100;
mpc.bus = [
\t1\t3\t0\t0\t0\t0\t1\t1\t0\t135\t1\t1.1\t0.9;
\t2\t2\t0\t0\t0\t0\t1\t1\t0\t135\t1\t1.1\t0.9;
\t3\t1\t180\t30\t0\t0\t1\t1\t0\t135\t1\t1.1\t0.9;
];
mpc.gen = [
\t1\t0\t0\t100\t-100\t1\t100\t1\t100\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0;
\t1\t10\t5\t100\t-100\t1.02\t50\t1\t100\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0;
\t1\t0\t0\t100\t-100\t1\t100\t1\t100\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0;
\t2\t0\t0\t100\t-100\t1\t100\t1\t200\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0;
];
mpc.branch = [
\t1\t2\t0.01\t0.1\t0.02\t0\t0\t0\t0\t0\t1\t-360\t360;
\t1\t3\t0.01\t0.1\t0.02\t0\t0\t0\t0\t0\t1\t-360\t360;
\t2\t3\t0.01\t0.1\t0.02\t0\t0\t0\t0\t0\t1\t-360\t360;
];
mpc.gencost = [
\t1\t0\t0\t3\t0\t0\t50\t400\t100\t1000;
\t1\t0\t0\t3\t0\t0\t50\t400\t100\t1000;
\t1\t0\t0\t3\t0\t0\t50\t400\t100\t1000;
\t1\t0\t0\t3\t0\t0\t100\t2000\t200\t4000;
];
";

fn ties_case() -> Case {
    Case::parse(TIES).unwrap()
}

fn independent_dc() -> DcOpfOptions {
    let mut options = DcOpfOptions::default();
    options.identical_generators = IdenticalGenerators::Independent;
    options
}

fn independent_ac() -> AcOpfOptions {
    let mut options = AcOpfOptions::default();
    options.identical_generators = IdenticalGenerators::Independent;
    options
}

#[test]
fn identical_generators_are_found_by_their_opf_inputs() {
    let case = ties_case();
    // Row 1's start, voltage setpoint and mbase differ, which the OPF's problem doesn't see
    assert_eq!(identical_generators(&case), vec![vec![0, 1, 2]]);

    // Any limit or cost that differs splits a unit off
    for change in [
        |case: &mut Case| case.generator[1].qmax_mvar = 99.0,
        |case: &mut Case| case.generator[1].pmin_mw = 1.0,
        |case: &mut Case| case.generator[1].pc1_mw = 1.0,
        |case: &mut Case| {
            case.gencost.as_mut().unwrap()[1] = GenCost::PiecewiseLinear {
                startup: 0.0,
                shutdown: 0.0,
                points: vec![(0.0, 0.0), (50.0, 400.0), (100.0, 1001.0)],
            }
        },
    ] {
        let mut changed = ties_case();
        change(&mut changed);
        assert_eq!(identical_generators(&changed), vec![vec![0, 2]]);
    }

    // Startup and shutdown costs play no part, and -0.0 is 0.0
    let mut changed = ties_case();
    if let GenCost::PiecewiseLinear { startup, .. } = &mut changed.gencost.as_mut().unwrap()[1] {
        *startup = 500.0;
    }
    changed.generator[1].pmin_mw = -0.0;
    assert_eq!(identical_generators(&changed), vec![vec![0, 1, 2]]);

    // A unit out of service isn't in a group, and a lone unit isn't a group
    let mut changed = ties_case();
    changed.generator[0].status = false;
    assert_eq!(identical_generators(&changed), vec![vec![1, 2]]);
    changed.generator[1].status = false;
    assert!(identical_generators(&changed).is_empty());

    // A case's reactive costs count too, where it has them
    let mut changed = ties_case();
    let mut costs = changed.gencost.clone().unwrap();
    let flat = GenCost::Polynomial {
        startup: 0.0,
        shutdown: 0.0,
        coeffs: vec![0.0, 0.0],
    };
    costs.extend([flat.clone(), flat.clone(), flat.clone(), flat]);
    costs[5] = GenCost::Polynomial {
        startup: 0.0,
        shutdown: 0.0,
        coeffs: vec![1.0, 0.0],
    };
    changed.gencost = Some(costs);
    assert_eq!(identical_generators(&changed), vec![vec![0, 2]]);
}

#[test]
fn tied_dc_units_split_their_output_equally() {
    let case = ties_case();
    let tied = DcOpfModel::new(&case)
        .unwrap()
        .solve(&case, &DcOpfOptions::default())
        .unwrap();
    assert!(tied.converged(), "{:?}", tied.status);
    for row in [1, 2] {
        assert!(
            (tied.pg_mw[row] - tied.pg_mw[0]).abs() < 1e-6,
            "{:?}",
            tied.pg_mw
        );
        assert!((tied.mu_pmin[row] - tied.mu_pmin[0]).abs() < 1e-6);
        assert!((tied.mu_pmax[row] - tied.mu_pmax[0]).abs() < 1e-6);
    }
    assert!((tied.pg_mw[0] - 60.0).abs() < 1e-4, "{:?}", tied.pg_mw);
    assert!((tied.lam_p[2] - 12.0).abs() < 1e-4, "{:?}", tied.lam_p);

    // Two tie rows, after MATPOWER's; without them the problem is MATPOWER's, with the same
    //   objective where it converges
    let independent = DcOpfModel::new(&case)
        .unwrap()
        .solve(&case, &independent_dc())
        .unwrap();
    let rows = |s: &ybus_powerflow::opf::dc::DcOpfSolution| s.solver.multipliers.mu_l.len();
    assert_eq!(rows(&tied), rows(&independent) + 2);
    if independent.converged() {
        assert!((tied.objective - independent.objective).abs() < 1e-6 * tied.objective);
    }
}

#[test]
fn tied_ac_units_split_both_outputs_equally() {
    let case = ties_case();
    let tied = AcOpfModel::new(&case)
        .unwrap()
        .solve(&case, &AcOpfOptions::default())
        .unwrap();
    assert!(tied.converged(), "{:?}", tied.status);
    for row in [1, 2] {
        assert!(
            (tied.pg_mw[row] - tied.pg_mw[0]).abs() < 1e-5,
            "{:?}",
            tied.pg_mw
        );
        assert!(
            (tied.qg_mvar[row] - tied.qg_mvar[0]).abs() < 1e-5,
            "{:?}",
            tied.qg_mvar
        );
    }
    // Four tie rows: real and reactive, for rows 1 and 2
    let independent = AcOpfModel::new(&case)
        .unwrap()
        .solve(&case, &independent_ac())
        .unwrap();
    let rows = |s: &ybus_powerflow::opf::ac::AcOpfSolution| s.solver.multipliers.mu_l.len();
    assert_eq!(rows(&tied), rows(&independent) + 4);
    if independent.converged() {
        assert!((tied.objective - independent.objective).abs() < 1e-6 * tied.objective);
    }
}

#[test]
fn fixed_outputs_and_power_factors_get_no_tie() {
    // Equal limits already fix an output, which a tie would repeat
    let mut case = ties_case();
    for generator in case.generator.iter_mut().take(3) {
        generator.qmin_mvar = 10.0;
        generator.qmax_mvar = 10.0;
    }
    let tied = AcOpfModel::new(&case)
        .unwrap()
        .solve(&case, &AcOpfOptions::default())
        .unwrap();
    let independent = AcOpfModel::new(&case)
        .unwrap()
        .solve(&case, &independent_ac())
        .unwrap();
    let rows = |s: &ybus_powerflow::opf::ac::AcOpfSolution| s.solver.multipliers.mu_l.len();
    assert_eq!(rows(&tied), rows(&independent) + 2, "real outputs only");
    assert!(tied.converged(), "{:?}", tied.status);
}

#[test]
fn a_kept_model_solves_a_case_whose_groups_changed_as_a_new_model_does() {
    let case = ties_case();
    let mut changed = ties_case();
    changed.generator[2].pmax_mw = 90.0;
    let dc = DcOpfModel::new(&case).unwrap();
    let options = DcOpfOptions::default();
    assert_eq!(
        dc.solve(&changed, &options).unwrap(),
        DcOpfModel::new(&changed)
            .unwrap()
            .solve(&changed, &options)
            .unwrap()
    );
    let ac = AcOpfModel::new(&case).unwrap();
    let options = AcOpfOptions::default();
    assert_eq!(
        ac.solve(&changed, &options).unwrap(),
        AcOpfModel::new(&changed)
            .unwrap()
            .solve(&changed, &options)
            .unwrap()
    );
}

#[test]
fn warm_starts_map_across_models_with_different_groups() {
    let case = ties_case();
    for options in [DcOpfOptions::default(), independent_dc()] {
        let batch = dc_opf_outages(
            &case,
            &[OpfOutage::generator(1), OpfOutage::generator(3)],
            &options,
            BatchStart::Warm,
        )
        .unwrap();
        assert!(batch.warm);
        for outage in &batch.outages {
            assert!(outage.as_ref().unwrap().converged());
        }
    }
    for options in [AcOpfOptions::default(), independent_ac()] {
        let batch = ac_opf_outages(
            &case,
            &[OpfOutage::generator(1), OpfOutage::generator(3)],
            &options,
            BatchStart::Warm,
        )
        .unwrap();
        assert!(batch.warm);
        for outage in &batch.outages {
            assert!(outage.as_ref().unwrap().converged());
        }
    }

    // A start mapped from a tied solve, onto a model solved without ties, and the reverse
    let mut outage = ties_case();
    outage.generator[1].status = false;
    let (base, model) = (
        DcOpfModel::new(&case).unwrap(),
        DcOpfModel::new(&outage).unwrap(),
    );
    for (from, to) in [
        (DcOpfOptions::default(), independent_dc()),
        (independent_dc(), DcOpfOptions::default()),
    ] {
        let previous = base.solve(&case, &from).unwrap();
        let mapped = model
            .map_start(&outage, &base, &case, &previous.solver)
            .unwrap();
        let warm = model
            .solve_from(&outage, &to, OpfStart::Mapped(&mapped))
            .unwrap();
        assert!(warm.converged(), "{:?}", warm.status);
    }
    let (base, model) = (
        AcOpfModel::new(&case).unwrap(),
        AcOpfModel::new(&outage).unwrap(),
    );
    for (from, to) in [
        (AcOpfOptions::default(), independent_ac()),
        (independent_ac(), AcOpfOptions::default()),
    ] {
        let previous = base.solve(&case, &from).unwrap();
        let mapped = model
            .map_start(&outage, &base, &case, &previous.solver)
            .unwrap();
        let warm = model
            .solve_from(&outage, &to, OpfStart::Mapped(&mapped))
            .unwrap();
        assert!(warm.converged(), "{:?}", warm.status);
    }
}

#[test]
fn marginal_ties_count_units_inside_a_linear_piece_at_one_price() {
    let case = ties_case();
    let tied = IdenticalGenerators::Tied;
    let independent = IdenticalGenerators::Independent;
    let ties = |pg: &[f64], mode| marginal_ties(&case, pg, OpfModel::Dc, mode).unwrap();
    let found = |groups, units| {
        let mut ties = MarginalTies::default();
        (ties.groups, ties.units) = (groups, units);
        ties
    };

    // The three at 60 MW share 12 $/MWh; tied, they count once, so there's no tie
    assert_eq!(ties(&[60.0, 60.0, 60.0, 0.0], independent), found(1, 3));
    assert_eq!(ties(&[60.0, 60.0, 60.0, 0.0], tied), found(0, 0));
    // At a breakpoint or a limit, a unit isn't inside a piece
    assert_eq!(ties(&[50.0, 60.0, 60.0, 0.0], independent), found(1, 2));
    assert_eq!(ties(&[100.0, 60.0, 0.0, 0.0], independent), found(0, 0));
    // Different segments are different prices; the extension past the last point is the
    //   last segment's
    assert_eq!(ties(&[40.0, 60.0, 70.0, 0.0], independent), found(1, 2));
    // Unit 3's 20 $/MWh matches nobody's
    assert_eq!(ties(&[60.0, 0.0, 0.0, 150.0], independent), found(0, 0));

    // A linear polynomial is one piece; a quadratic has none
    let mut linear = ties_case();
    let line = |c1: f64| GenCost::Polynomial {
        startup: 0.0,
        shutdown: 0.0,
        coeffs: vec![0.0, c1, 5.0],
    };
    linear.gencost = Some(vec![line(12.0), line(13.0), line(12.0), line(12.0)]);
    assert_eq!(
        marginal_ties(
            &linear,
            &[60.0, 60.0, 60.0, 150.0],
            OpfModel::Dc,
            independent
        )
        .unwrap(),
        found(1, 3)
    );
    let mut quadratic = linear.clone();
    quadratic.gencost.as_mut().unwrap()[3] = GenCost::Polynomial {
        startup: 0.0,
        shutdown: 0.0,
        coeffs: vec![0.01, 12.0, 5.0],
    };
    assert_eq!(
        marginal_ties(
            &quadratic,
            &[60.0, 60.0, 60.0, 150.0],
            OpfModel::Dc,
            independent
        )
        .unwrap(),
        found(1, 2)
    );

    // In the AC OPF, only units at one bus tie: unit 3, at bus 2, at the others' price, doesn't
    let ac = |case: &Case, pg: &[f64]| marginal_ties(case, pg, OpfModel::Ac, independent).unwrap();
    assert_eq!(ac(&linear, &[60.0, 60.0, 60.0, 150.0]), found(1, 2));
    assert_eq!(ac(&case, &[60.0, 60.0, 60.0, 0.0]), found(1, 3));

    assert!(marginal_ties(&case, &[60.0], OpfModel::Dc, tied).is_err());
}
