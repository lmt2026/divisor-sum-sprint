# Divisor Sum Sprint

Exact sum-of-divisors sigma(x) for up to 128 integers below 2^62, in pure
Python 3.13 with no dependencies.

## How it works

1. **Batch small-factor stripping** — small primes up to 1000 are grouped into
   primorial chunks; one `gcd` per chunk tells whether any of its primes
   divide the input, so smooth inputs shed their small factors almost free.
2. **Deterministic Miller-Rabin** — Sinclair's seven-base set settles
   primality for every 64-bit input; primes answer `n + 1` immediately.
3. **Brent's Pollard rho** — batched-gcd rho splits hard composite
   remainders (semiprimes, prime powers via a perfect-square fast path).
4. Sigma is accumulated multiplicatively from the factorisation.

## Usage

Input: first line `N`, then `N` lines each holding one integer.
Output: one line per input with the sum of its positive divisors.

```
$ printf '3\n6\n28\n97\n' | python3 main.py
12
56
98
```

MIT licensed.
