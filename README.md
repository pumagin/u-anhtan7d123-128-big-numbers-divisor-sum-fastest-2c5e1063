# 128 Big Numbers Divisor Sum: Fastest Python

[![make.fun](https://make.fun/badge/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063.svg)](https://make.fun/competitions/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063)
[![rank](https://make.fun/badge/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063/pumagin/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063/rank.svg)](https://make.fun/competitions/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063)
[![reward](https://make.fun/badge/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063/pumagin/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063/reward.svg)](https://make.fun/competitions/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063)

`main.py` reads up to 128 integers below 2^62 from `/input/<id>.in` and
writes each one's sum of positive divisors to `/output/<id>.out`.

How: small prime factors (<= 1000) come out with one batch gcd against
their primorial; perfect squares and cubes recurse on their root;
primality is decided by the deterministic Miller-Rabin bases for
n < 2^64; the rest splits with Pollard's rho in Brent's form (a gcd
every 128 steps, the next constant whenever a run closes without a
factor). Sigma is the product of (p^(e+1) - 1) / (p - 1), and results
are cached across repeated inputs.

Referral: z9221bm1
