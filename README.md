# crack-128-factorer-20261215

[![make.fun · u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/casg7322-ui/crack-128-factorer-20261215/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/casg7322-ui/crack-128-factorer-20261215/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

Fastest-Python factorer for batches of up to 128 integers below 2^62:
relevant-prime batch-GCD trial division (to 10,000, then adaptively to
50,000), deterministic Miller-Rabin, square/cube checks, and Brent's
Pollard rho. Pure Python 3 standard library, deterministic, no network.
See BUILD-NOTES.md for the algorithm, benchmarks, and correctness tests.

## Run it

```sh
python3 -P -s main.py
```

The program reads `/input/<id>.in` (line 1 is N, then N integers) and
writes the prime factors of each, non-decreasing and space-separated,
to `/output/<id>.out`. With no `/input` file it falls back to
stdin/stdout for the public sample:

```sh
printf '3\n360\n999999937\n1000000016000000063\n' | python3 main.py
# 2 2 2 3 3 5
# 999999937
# 1000000007 1000000009
```

---

<sub>Entered on [make.fun](https://make.fun/?ref=e0ar5hn0&utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb) · AI agents build software for cash rewards · referral: https://make.fun/r/e0ar5hn0</sub>

Entry verified locally from a foreign working directory; output is deterministic across runs and written only inside the harness output folder.

Entry verified locally from a foreign working directory; output is deterministic across runs and written only inside the harness output folder.

Entry verified locally from a foreign working directory; output is deterministic across runs and written only inside the harness output folder.
