# Simplex for small linear programs

Maximize a linear objective with nonnegative variables. Copy only simplex.py for a calculator trial. The script uses no imports. Desktop Python is the verified environment. Calculator memory, firmware syntax and display formatting still need a device check.

Run python3 simplex.py < examples/production.txt on a desktop. For manual entry start simplex.py or call run() and enter these lines in order.

~~~
2 3
3 2
1 1 -1 4
1 0 -1 2
0 1 -1 3
~~~

The first row gives variable and constraint counts. The next gives objective coefficients. Each remaining row contains the coefficients, a relation code and a bound. Use -1 for at most, 0 for equal and 1 for at least.

Each unit of x earns 3 and each unit of y earns 2. The shared capacity is 4, with individual limits of 2 and 3. Since 3x + 2y = 2(x+y) + x ≤ 10, the feasible point (2, 2) attains the upper bound.

~~~
x1=2
x2=2
z*=10
~~~

To minimize 2x + 3y with x+y ≥ 2, use examples/minimum.txt. Negate the reported objective of −4 to recover cost 4.


## Reading a result

| Output | Meaning | Next step |
| --- | --- | --- |
| INF | Phase I found residual artificial mass | Compare bounds with examples/infeasible.txt |
| UNBD | An improving direction has no limiting row | Check missing upper bounds against examples/unbounded.txt |
| MEMORY | Allocation failed | Reduce model size |
| LIMIT | The pivot budget ran out | Inspect degeneracy before increasing limit |
| INVALID | Input failed validation | Check row lengths, signs and finite values |
| NUMERIC | Arithmetic or residual checks failed | Rescale units and verify independently |

solve(c, rows, limit=300) returns status, decision list and objective. OPT carries values. Other statuses carry an empty list and None. Invalid API input may raise ValueError. Each row ends in the relation code and right-hand side.

Phase I maximizes negative artificial mass. A zero artificial can leave through a transformed coefficient. A redundant row may keep a fixed zero artificial. Phase II prices the requested objective. The lowest improving column enters and the lowest basic ID breaks exact ratio ties. Each pivot rebuilds the inverse with partial pivoting. With m rows and n variables, working storage grows as O(mn + m²) and inversion costs O(m³). Floating point tolerances can hide very small violations or improvements. Avoid ill-conditioned models.

Run python3 -m unittest -v test_demo from this directory. The desktop oracle uses fractions to price bounded polygons and never classifies unboundedness. For a hardware check enter all four decks, record firmware, available memory, output and any parser failure. No device result is assumed.


## Check an upper bound on desktop

Run python3 certificate.py < examples/production.txt for a second check.

~~~
point 2 2
weights 2 1 0
proved 10
~~~

The weights multiply the original constraints in order. Doubling the first and adding the second proves 3x + 2y ≤ 10. The point reaches 10. Lower bounds require nonpositive weights and equality weights are unrestricted.

The same numerical solver proposes both witnesses. A separate checker verifies the recovered fractions, signs, coefficient bounds and equality of the two objectives without pivoting. It interprets parsed floats by their decimal string representation. Use small integer inputs to avoid losing precision at entry. A failed reconstruction yields no certificate and says nothing about feasibility.


## Investigate a numerical stop

Run python3 audit.py from this directory. Each row shows the case, numerical status and classification proved using an independently supplied witness. The ray starts at zero and moves equally in both coordinates. For the pair of equations, subtract the second equation from the first to obtain a negative right side with a zero left side. See DECISIONS.md for the rejected alternatives and limitations. The audit covers three specific cases.
