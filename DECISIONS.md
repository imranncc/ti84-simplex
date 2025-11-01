# Decisions after testing

## Stop when pricing is unresolved

Maximize x − 0.9999999999y with x ≤ y and nonnegative coordinates. The previous desktop release returned OPT at (0, 0). Moving both coordinates by one improves the objective by 0.0000000001 and preserves feasibility. A larger gain of 0.1 already produced UNBD.

Keep a true zero as a tie. Return NUMERIC when a computed positive gain is at or below the tolerance. This can stop an otherwise solvable model on roundoff. Revisit if the exact reference suite starts losing ordinary cases. A gain rounded all the way to zero before comparison remains invisible.


## Keep Phase I uncertainty visible

The original review accepted x ≤ −0.000000000001 with x ≥ 0 and accepted x = 1 together with x = 1.0000000001. Both produced OPT. Calling every tiny residual infeasible would overstate floating point accuracy. Preserve INF for a clear contradiction and return NUMERIC for small positive residuals. Exact duplicates must still solve.
