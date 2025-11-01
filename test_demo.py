import unittest
import simplex as s


class DemoTests(unittest.TestCase):
    def test_validate_the_variable_and_constraint_counts(self):
        self.assertEqual(s.dimensions("2 0"), (2, 0))
        for line in ["2", "2 3 4", "1.5 2", "0 1", "1 -1"]:
            self.assertRaises(ValueError, s.dimensions, line)

    def test_reject_nonfinite_coefficients_and_incomplete_rows(self):
        self.assertEqual(s.numbers(" .5  2e1 ", 2), [.5, 20])
        for line in ["1", "1 2 3", "nan 0", "0 inf", "a 1"]:
            self.assertRaises(ValueError, s.numbers, line, 2)

    def test_read_constraint_signs_without_truncating_fractional_values(self):
        for sign in [-1, 0, 1, -1.1, 2]:
            read = iter(["1 1", "1", "2 %s 4" % sign]).__next__
            if sign in [-1, 0, 1]:
                self.assertEqual(s.read_model(read)[1][0][1], sign)
            else:
                self.assertRaises(ValueError, s.read_model, read)

    def test_normalize_negative_bounds_without_changing_the_input(self):
        for sign in (-1, 0, 1):
            row = [-2, sign, -3]
            self.assertEqual(s.normalize(row), [2, -sign, 3])
            self.assertEqual(row[-1], -3)

    def test_scale_constraint_coefficients_before_pivot_selection(self):
        self.assertEqual(s.scaled([2., 4., -1., 6.]), [.5, 1., -1., 1.5])
        self.assertEqual(s.scaled([1e-12, 0, 2e-12]), [1., 0, 2.])
        self.assertEqual(s.scaled([0, 1, 4]), [0, 1, 4])

    def test_compute_dot_products_and_basis_values_with_finite_checks(self):
        self.assertEqual(s.apply([[2, 1], [-1, 3]], [3, 4]), [10, 9])
        self.assertRaises(ArithmeticError, s.dot, [1e300], [1e300])

    def test_pivot_on_the_strongest_available_basis_entry(self):
        a = [[1e-8, 1.], [1., 1.]]
        x = s.apply(s.inverse(a), [2., 3.])
        for y, expected in zip(s.apply(a, x), [2, 3]):
            self.assertAlmostEqual(y, expected)
        self.assertRaises(ArithmeticError, s.inverse, [[1, 2], [2, 4]])

    def test_generate_slack_and_surplus_columns_on_demand(self):
        r = [[2, -1, 5], [3, 1, 7], [4, 0, 1]]
        self.assertEqual(s.column(r, 1, 0), [2, 3, 4])
        self.assertEqual(s.column(r, 1, 1), [1, 0, 0])
        self.assertEqual(s.column(r, 1, 2), [0, -1, 0])
        self.assertEqual(s.column(r, 1, 6), [0, 0, 1])

    def test_choose_a_starting_basis_for_mixed_constraint_types(self):
        r = [[1, -1, 3], [1, 0, 2], [1, 1, 1]]
        b = s.initial(r, 1)
        self.assertEqual(b, [1, 5, 6])
        self.assertEqual(s.apply(s.basis_inverse(r, 1, b), [3, 2, 1]), [3, 2, 1])

    def test_price_the_current_basis_against_either_objective(self):
        inv = [[1, -2], [0, 1]]
        self.assertEqual(s.prices(inv, [0, 4], [3], 1), [0, -1])
        self.assertEqual(s.prices(inv, [0, 4], [3], 2), [3, -6])

    def test_exclude_basic_variables_and_missing_equality_slacks(self):
        self.assertEqual(list(s.candidates([[1, 0, 2], [2, -1, 5]], 1, [3, 0])), [2])

    def test_select_the_first_improving_nonbasic_variable(self):
        with self.assertRaises(ArithmeticError):
            s.entering([[1,-1,-1,0]], [1,-.9999999999], [0], [1], 2)
        self.assertEqual(s.entering([], [1, 20], [], [], 2), 0)
        self.assertEqual(s.entering([[1, 0, 1]], [1], [2], [-1], 1), 0)

    def test_break_minimum_ratio_ties_by_the_leaving_variable_id(self):
        self.assertEqual(s.leaving([7, 2], [2, 4], [1, 2]), 1)
        self.assertEqual(s.leaving([2, 7], [2, 4], [1, 2]), 0)
        self.assertEqual(s.leaving([1], [1], [-1]), -1)
        self.assertRaises(ArithmeticError, s.leaving, [1], [1], [1e-13])

    def test_reject_a_numerically_infeasible_basic_solution(self):
        self.assertEqual(s.basic_values([[1]], [-1e-12]), [0])
        self.assertRaises(ArithmeticError, s.basic_values, [[1]], [-0.01])

    def test_limit_basis_exchanges_across_both_phases(self):
        ids, b = [2], [1]
        self.assertTrue(s.exchange(ids, 0, 1, b))
        self.assertFalse(s.exchange(ids, 0, 0, b))
        self.assertEqual(ids, [1])

    def test_advance_the_revised_simplex_basis_until_pricing_stops(self):
        r = [[1, -1, 2]]
        self.assertEqual(s.optimize(r, [1], [1], [1], 2), ("OPT", [2]))
        self.assertEqual(s.optimize(r, [1], [1], [0], 2), ("LIMIT", []))

    def test_drive_artificial_variables_down_during_phase_i(self):
        for r, expected in [([[1, 0, 1]], "OPT"), ([[1, 0, 1], [1, 0, 2]], "INF"), ([[1, 1, 2]], "OPT")]:
            ids = s.initial(r, 1)
            self.assertEqual(s.phase_one(r, [1], ids, [10]), expected)

    def test_remove_zero_artificials_using_transformed_coefficients(self):
        r = [[1, 1, 0, 0], [1, -1, 0, 0]]
        ids = s.initial(r, 2)
        self.assertTrue(s.cleanup(r, 2, ids, [3]))
        self.assertEqual(ids, [0, 1])
        r = [[1, 0, 1], [1, 0, 1]]
        ids = [0, 4]
        self.assertTrue(s.cleanup(r, 1, ids, [0]))
        self.assertEqual(ids, [0, 4])

    def test_recover_decision_values_without_exposing_auxiliary_columns(self):
        self.assertEqual(s.unpack([1, 3], [5, 2], 2), [0, 5])
        self.assertRaises(ArithmeticError, s.unpack, [2], [1], 1)

    def test_check_each_answer_against_the_unscaled_constraints(self):
        self.assertFalse(s.valid([-1], []))
        for sign, x in [(-1, 3), (0, 1), (1, 1)]:
            self.assertFalse(s.valid([x], [[1, sign, 2]]))
        self.assertTrue(s.valid([2], [[1, 0, 2]]))

    def test_solve_both_phases_with_one_bounded_public_entry_point(self):
        model = [[1, 1, -1, 4], [1, 0, -1, 2], [0, 1, -1, 3]]
        self.assertEqual(s.solve([3, 2], model), ("OPT", [2, 2], 10))
        self.assertEqual(s.solve([1], [[1, 1, 1], [1, -1, 3]])[2], 3)
        self.assertEqual(s.solve([1], [[1, 1, 2], [1, -1, 1]])[0], "INF")
        self.assertEqual(s.solve([1], [[1, 1, 1]])[0], "UNBD")
        for model in ([[1,-1,-1e-12]], [[1,0,1],[1,0,1.0000000001]]):
            self.assertEqual(s.solve([1], model)[0], "NUMERIC")
        self.assertEqual(s.solve([1,-.9999999999], [[1,-1,-1,0]])[0], "NUMERIC")
        self.assertEqual(s.solve([1], [[1, 1, 1]], 0)[0], "LIMIT")

    def test_check_pricing_near_the_objective_precision_limit(self):
        self.assertEqual(s.solve([1, 1e-12], [[1, 0, -1, 1]])[0], "NUMERIC")
        self.assertEqual(s.solve([1e-12], [[1, -1, 1]])[2], 1e-12)

    def test_cover_the_degenerate_four_variable_cycling_example(self):
        rows = [[.5, -5.5, -2.5, 9, -1, 0], [.5, -1.5, -.5, 1, -1, 0], [1, 0, 0, 0, -1, 1]]
        self.assertEqual(s.solve([10, -57, -9, -24], rows, 15)[2], 1)

    def test_check_redundant_equations_against_inconsistent_bounds(self):
        self.assertEqual(s.solve([1], [[1, 0, 2], [2, 0, 4], [0, 0, 0]])[2], 2)
        self.assertEqual(s.solve([1], [[0, 0, 1]])[0], "INF")

    def test_preserve_optima_under_row_reversal_and_rescaling(self):
        for a in [1e-8, 1, 100, 1e8]:
            rows = [[-a, 1, -3*a], [a, 1, a]]
            copy = [r[:] for r in rows]
            for model in (rows, rows[::-1]):
                self.assertAlmostEqual(s.solve([1], model)[2], 3)
            self.assertEqual(rows, copy)

    def test_exercise_flat_objectives_and_unconstrained_variables(self):
        self.assertEqual(s.solve([0, -1], [])[2], 0)
        self.assertEqual(s.solve([1], [])[0], "UNBD")
        self.assertEqual(s.solve([1, 1], [[1, 1, -1, 4]])[2], 4)

    def test_print_decision_values_and_the_objective_at_ten_digits(self):
        lines = []
        s.render(("OPT", [1/3], 2), lines.append)
        s.render(("LIMIT", [], None), lines.append)
        self.assertEqual(lines, ["x1=0.3333333333", "z*=2", "LIMIT"])

    def test_report_malformed_or_incomplete_terminal_input(self):
        for lines, last in [([], "INVALID"), (["1 1","1","1 -1.1 2"], "INVALID"),
                            (["1 1","1","1 0 1"], "z*=1")]:
            out = []
            s.run(iter(lines).__next__, out.append)
            self.assertEqual(out[-1], last)

    def test_keep_allocation_failures_separate_from_infeasibility(self):
        def fail():
            raise MemoryError()
        out = []
        s.run(fail, out.append)
        self.assertEqual(out, ["MEMORY"])

    def test_run_the_production_model_from_standard_input(self):
        import subprocess, sys
        from pathlib import Path
        out = subprocess.check_output([sys.executable, "simplex.py"],
            input=Path("examples/production.txt").read_bytes(), timeout=4)
        self.assertEqual(out, b"x1=2\nx2=2\nz*=10\n")

    def test_demonstrate_minimization_with_a_negated_objective(self):
        from pathlib import Path
        out = []
        s.run(iter(Path("examples/minimum.txt").read_text().splitlines()).__next__, out.append)
        self.assertEqual(out, ["x1=2", "x2=0", "z*=-4"])

    def test_contrast_infeasible_and_unbounded_input_decks(self):
        from pathlib import Path
        for case, status in [("infeasible","INF"), ("unbounded","UNBD")]:
            out = []
            s.run(iter(Path("examples/"+case+".txt").read_text().splitlines()).__next__, out.append)
            self.assertEqual(out, [status])

    def test_intersect_pairs_of_boundaries_with_exact_fractions(self):
        from oracle import cross, Fraction
        self.assertIsNone(cross([1,2,0,1], [2,4,0,3]))
        self.assertEqual(cross([3,0,0,1], [0,1,0,2]), (Fraction(1,3), 2))

    def test_price_feasible_vertices_independently_of_the_solver(self):
        from oracle import maximum
        self.assertEqual(maximum([2,1], [[1,1,-1,3]]), 6)
        self.assertIsNone(maximum([1,1], [[1,1,-1,-1]]))

    def test_compare_mixed_constraints_against_180_exact_programs(self):
        from oracle import maximum
        for a, b in [(2,1), (1,-2), (-1,1), (0,1)]:
            for sign in (-1,0,1):
                for limit in (-2,0,1,4,11):
                    rows = [[1,0,-1,3],[0,1,-1,4],[a,b,sign,limit]]
                    for c in ([1,2],[-2,1],[1,-3]):
                        z = maximum(c, rows)
                        status, x, got = s.solve(c, rows)
                        with self.subTest(c=c, rows=rows):
                            if z is None:
                                self.assertEqual(status, "INF")
                            else:
                                self.assertEqual(status, "OPT")
                                self.assertAlmostEqual(got, float(z))

    def test_walk_through_the_production_optimum_by_hand(self):
        from pathlib import Path
        readme = Path("README.md").read_text()
        self.assertIn(Path("examples/production.txt").read_text(), readme)
        self.assertIn("z*=10", readme)

    def test_document_solver_limits_and_recovery_actions(self):
        from pathlib import Path
        text = Path("README.md").read_text()
        for label in ("INF","UNBD","MEMORY","LIMIT","INVALID","NUMERIC"):
            self.assertIn("| "+label+" |", text)

    def test_expand_each_constraint_into_signed_dual_weights(self):
        import certificate as cert
        self.assertEqual(cert.weights([[1,-1,2],[1,1,1],[3,0,4]]),
                         [(0,1),(1,-1),(2,1),(2,-1)])

    def test_construct_the_dual_bound_for_a_maximization_problem(self):
        import certificate as cert
        rows = [[1,1,-1,4], [1,0,-1,2], [0,1,-1,3]]
        self.assertEqual(cert.dual([3,2], rows), ([-4,-2,-3], [[1,1,0,1,3],[1,0,1,1,2]]))

    def test_recover_one_signed_multiplier_per_original_constraint(self):
        import certificate as cert
        rows = [[1,0,2],[1,1,1]]
        self.assertEqual(cert.combine(rows,[1,3,5]),[-2,-5])
        with self.assertRaises(ValueError):
            cert.combine(rows,[1])

    def test_recover_small_fractions_from_candidate_solutions(self):
        import certificate as cert
        self.assertEqual(cert.recover([1/3]), [cert.Fraction(1,3)])
        with self.assertRaises(ValueError):
            cert.recover([float("inf")])

    def test_check_primal_feasibility_with_rational_arithmetic(self):
        import certificate as cert
        for x in ([-1],[],[1.0000000001]):
            self.assertFalse(cert.feasible(1, [[1,-1,1]], x))
        self.assertTrue(cert.feasible(1, [[3,0,1]], [cert.Fraction(1,3)]))

    def test_verify_multiplier_signs_and_objective_domination(self):
        import certificate as cert
        rows = [[1,1,1],[1,-1,2]]
        self.assertTrue(cert.dominates([1],rows,[-1,2]))
        for y in ([1,0],[0,0],[]):
            self.assertFalse(cert.dominates([1],rows,y))

    def test_accept_a_certificate_only_at_zero_duality_gap(self):
        import certificate as cert
        rows = [[1,1,-1,4],[1,0,-1,2],[0,1,-1,3]]
        self.assertEqual(cert.verify([3,2],rows,[2,2],[2,1,0]),10)
        self.assertIsNone(cert.verify([3,2],rows,[1,2],[2,1,0]))
        self.assertIsNone(cert.verify([3,2],rows,[3,1],[2,0,0]))

    def test_generate_checked_witnesses_for_bounded_examples(self):
        import certificate as cert
        self.assertEqual(cert.prove([1], [[3,0,1]])[2], cert.Fraction(1,3))
        self.assertEqual(cert.prove([-1], [[1,1,2]])[2], -2)
        self.assertEqual(cert.prove([-1], [])[2], 0)
        self.assertIsNone(cert.prove([1], []))

    def test_print_the_primal_point_and_its_matching_upper_bound(self):
        import subprocess, sys
        from pathlib import Path
        out = subprocess.check_output([sys.executable,"certificate.py"],
            input=Path("examples/production.txt").read_text(),text=True,timeout=4)
        self.assertEqual(out, "point 2 2\nweights 2 1 0\nproved 10\n")
        self.assertIn(out, Path("README.md").read_text())

    def test_bracket_the_pricing_tolerance_with_an_improving_ray(self):
        for delta, expected in [(0,"OPT"), (1e-12,"NUMERIC"), (1e-10,"NUMERIC"),
                                (1e-8,"UNBD"), (.1,"UNBD")]:
            with self.subTest(delta=delta):
                result = s.solve([1,-1+delta], [[1,-1,-1,0]])
                self.assertEqual(result[0], expected)
                if expected != "OPT":
                    self.assertEqual(result[1:], ([],None))

    def test_distinguish_contradictory_bounds_from_exact_duplicates(self):
        for gap, status in [(0,"OPT"), (1e-10,"NUMERIC"), (1e-5,"INF")]:
            for rows in ([[1,0,1],[1,0,1+gap]], [[1,1,gap],[1,-1,0]]):
                with self.subTest(rows=rows):
                    self.assertEqual(s.solve([1],rows)[0],status)

    def test_check_a_feasible_direction_against_every_original_constraint(self):
        import certificate as c
        rows = [[1,-1,0,3],[1,0,1,4]]
        self.assertTrue(c.direction(2,rows,[1,1]))
        for d in ([1,0],[-1,-1],[1], [0,1]):
            self.assertFalse(c.direction(2,rows,d))
        self.assertFalse(c.direction(2,[[1,1,-1,3]],[1,1]))

    def test_prove_unbounded_improvement_from_a_feasible_starting_point(self):
        import certificate as c
        from fractions import Fraction
        rows = [[1,-1,-1,0]]
        self.assertEqual(c.ray([1,-.9999999999], rows,[0,0],[1,1]),Fraction(1,10**10))
        self.assertIsNone(c.ray([1,-1],rows,[0,0],[1,1]))
        self.assertIsNone(c.ray([1,0],rows,[1,0],[1,1]))
        self.assertIsNone(c.ray([1,0],rows,[0,0],[1,0]))

    def test_check_infeasibility_through_a_weighted_contradiction(self):
        import certificate as c
        self.assertTrue(c.contradiction(1,[[1,-1,-1e-12]],[1]))
        rows = [[1,0,1],[1,0,1.0000000001]]
        self.assertTrue(c.contradiction(1,rows,[1,-1]))
        self.assertFalse(c.contradiction(1,rows,[-1,1]))
        self.assertFalse(c.contradiction(1,[[1,1,1]],[1]))
        self.assertFalse(c.contradiction(1,[[1,-1,0]],[1]))

    def test_replay_the_precision_failures_with_independent_witnesses(self):
        import subprocess, sys
        out = subprocess.check_output([sys.executable,"audit.py"],text=True,timeout=4)
        self.assertEqual(out.splitlines(), ["ray NUMERIC UNBD","bound NUMERIC INF","pair NUMERIC INF"])

    def test_no_false_proof_on_flat_ray(self):
        import certificate as cert
        for cost in ([0,0],[1,-1],[-2,1]):
            self.assertIsNone(cert.ray(cost, [[1,-1,-1,0]], [0,0],[1,1]))

    def test_no_false_proof_on_consistent_bounds(self):
        import certificate as cert
        for n in (0,1,2):
            self.assertFalse(cert.contradiction(1,[[1,1,n],[1,-1,n]],[-1,1]))
