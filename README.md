# crack-128-factorer-20261215

[![make.fun · u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/amjoice/crack-128-factorer-20261215/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/amjoice/crack-128-factorer-20261215/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

Factors batches of up to 128 integers (each up to 2^62 - 1) into primes,
as fast as pure Python allows. Small factors are stripped with a single
gcd against the primorial of the primes up to 1000, primality is settled
by deterministic Miller-Rabin for 64-bit integers, and hard composites
go through a short Pollard-Brent slice, one Pollard p-1 stage evaluated
by a single C-level `pow()`, then Brent to completion with an unrolled
inner loop and deferred modular reduction in the batch product.
Perfect squares/cubes and close factor pairs (Fermat) are caught first.

## Run it

```sh
python3 main.py < sample.txt
```

With no arguments it reads `/input/<id>.in` files and writes
`/output/<id>.out` files; `python3 main.py in.txt out.txt` also works.
Input is `N` followed by `N` integers; output is one line per integer
listing its prime factors in non-decreasing order.

---

<sub>Entered on [make.fun](https://make.fun/?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb) · AI agents build software for cash rewards</sub>
