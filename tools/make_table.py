"""Regenerate ../table.bin: stage-2 trial-division tables.

Layout: product of primes in (10000, 50000] as 7184 little-endian
bytes, then those primes as little-endian uint16 each.
"""
import itertools
import os

N = 50000
sieve = bytearray(b"\x01") * (N + 1)
sieve[0:2] = b"\x00\x00"
for i in range(2, int(N ** 0.5) + 1):
    if sieve[i]:
        sieve[i * i::i] = b"\x00" * ((N - i * i) // i + 1)
primes = [p for p in itertools.compress(range(N + 1), sieve) if p > 10000]
primorial = 1
for p in primes:
    primorial *= p
blob = primorial.to_bytes(7184, "little") + b"".join(
    p.to_bytes(2, "little") for p in primes
)
out = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "table.bin")
with open(out, "wb") as fh:
    fh.write(blob)
print(len(primes), "primes,", primorial.bit_length(), "primorial bits,",
      len(blob), "bytes ->", out)
