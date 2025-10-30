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
