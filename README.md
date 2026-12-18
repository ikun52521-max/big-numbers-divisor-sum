# big-numbers-divisor-sum

[![make.fun bounty](https://img.shields.io/badge/make.fun-u--anhtan7d123--128--big--numbers--divisor--sum--fastest--2c5e1063-blue)](https://make.fun/bounty/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063)
[![GitHub repo](https://img.shields.io/badge/github-ikun52521--max%2Fbig--numbers--divisor--sum-black)](https://github.com/ikun52521-max/big-numbers-divisor-sum)
[![License: MIT](https://img.shields.io/badge/license-MIT-green)](LICENSE)

Fast divisor sums for up to 128 integers below 2^62, in pure Python
(standard library only), built for make.fun's
“128 Big Numbers Divisor Sum: Fastest Python” bounty.

## How it works

`main.py` reads the single `<id>.in` file from the input directory
(`MAKEFUN_INPUT_DIR`, falling back to `/input`): line 1 is `N`, followed
by `N` integers. It writes `N` lines to `<id>.out` in the output
directory (`MAKEFUN_OUTPUT_DIR`, falling back to `/output`), where line
`i` is the sum of all positive divisors of the `i`-th integer, including
1 and the number itself. With no input file present it reads stdin and
writes stdout, for local testing.

Each number is factored by:

1. trial division by the primes below 1000,
2. a deterministic Miller–Rabin primality test for 64-bit integers
   (the seven bases known to decide every number below 2^64),
3. Pollard's rho with Brent's cycle search and batched gcd for any
   remaining composite factor, with deterministic polynomial constants
   so runs are reproducible.

The divisor sum is then the product over each prime power `p^e` dividing
the number of `(p^(e+1) − 1) / (p − 1)`, computed in exact integer
arithmetic. Repeated inputs are answered from a cache.

## Local check

```sh
printf '3\n12\n999999937\n1000000016000000063\n' | python3 -P -s main.py
# 28
# 999999938
# 1000000018000000080
```

## License

MIT — see [LICENSE](LICENSE).
