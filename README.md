# Exact computations for two Foulkes inequalities

Mingchang Liu

The four programs below use only the Python standard library. They take no input files. Run them with Python 3.10 or later, with assertions enabled. For comparison, [expected.txt](expected.txt) contains the output from each program. The square calculation takes several minutes on a laptop. The programs use integer arithmetic and, in one rank check, arithmetic over a prime field.

## Maps and rank defects in the Foulkes problem

* Run `python witness.py` to compute the multiplicities at degrees five and six. For the partition (12,12,6), the program checks the nonzero kernel vector and all 1,527 coefficients of its image under sparse transfer. A scaled minor of determinant 3,175,200 gives the lower bound on the rank.
* Run `python square_check.py` to check the seven polynomial determinants for the cubic test at equal orders. It verifies the signs of their forward differences. The remaining small orders from three to eight use elimination modulo 1,000,003. The column counts are totals across the separate tests at each order.

## A Foulkes inequality for two-column tails at gap two

* Run `python elimination.py` to check the seven polynomial eliminations in the gap-two character identity. The last remainder has empty support.
* Run `python one_row.py` for the finite coefficient check with a single row of length two below the first two rows. The reported tuples describe exceptions to an intermediate estimate.

These calculations check particular identities and finite cases. The mathematical reductions and their ranges are given in the papers. No program checks the general Foulkes conjecture.
