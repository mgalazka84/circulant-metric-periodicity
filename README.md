# Metric dimension of circulants with fixed jumps

This repository contains the verification code for *Eventual periodicity of the metric dimension of circulant graphs with fixed jumps*. A vertex of the circulant is a residue modulo its order. Its neighbors are obtained by adding or subtracting one of the specified jumps.

## Reproduce the checks

Use Python 3.9 or later. The script uses the standard library and takes no input files. Run it from the repository directory with assertions enabled (the default).

```sh
python verify.py
```

The program computes graph distances by breadth-first search. It compares the short-pair test with an all-pairs check, tests the endpoint move and the two opposite insertions, and checks the four-landmark classification for jumps 1 and 3. For the 14-vertex example it reconstructs the entries of Figure 3 directly from graph distances. Small minimum resolving sets are found by exhaustive enumeration, allowing translation to put one landmark at zero.

Expected output:

```text
Finite reduction and local candidate checks passed.
Nonlocal separations checked: 6308
Start/landmark insertion profiles checked: 73528
Rooted four-sets checked for jumps one and three: 46585
C_14(2,5): dimension 7, basis (0, 1, 2, 3, 4, 5, 6)
C_24(2,5): dimension 4, basis (0, 1, 4, 18)
```

## Use the two algorithms

`reduce_order(n, jumps, required=1)` returns a finite graph order with the same minimum number of landmarks. `resolves_locally(n, jumps, landmarks, required=1)` decides whether every pair has the required number of distinct witnesses. Both functions take positive integer jumps of greatest common divisor one and an order strictly greater than twice the maximum jump.

```python
from verify import reduce_order, resolves_locally

assert reduce_order(100_003, (2, 5)) == 16_003
assert resolves_locally(24, (2, 5), (0, 6, 16, 1))
assert not resolves_locally(14, (1, 3), (0, 1, 7, 8))
```
