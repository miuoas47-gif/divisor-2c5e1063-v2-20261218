# Divisor sums below 2^62: trial division, Miller-Rabin, Pollard-Brent.
from os import environ, listdir
from math import gcd, isqrt

primes = [i for i in range(2, 1000)
          if all(i % p for p in range(2, isqrt(i) + 1))]

def prime(n):
  for p in primes[:12]:
    if n % p == 0:
      return n == p
  d = n - 1
  s = (d & -d).bit_length() - 1
  d >>= s
  # Seven bases known to decide every n < 2^64.
  for a in (2, 325, 9375, 28178, 450775, 9780504, 1795265022):
    if a % n == 0:
      continue
    x = pow(a, d, n)
    if x == 1 or x == n - 1:
      continue
    for _ in range(s - 1):
      x = x * x % n
      if x == n - 1:
        break
    else:
      return False
  return True

def rho(n):
  # Brent's search, gcd every 128 steps; new constant on failure.
  c = 1
  while True:
    y, r, q, g = 2, 1, 1, 1
    while g == 1:
      x = y
      for _ in range(r):
        y = (y * y + c) % n
      k = 0
      while k < r and g == 1:
        ys = y
        for _ in range(min(128, r - k)):
          y = (y * y + c) % n
          q = q * abs(x - y) % n
        g = gcd(q, n)
        k += 128
      r *= 2
    if g == n:
      g = 1
      while g == 1:
        ys = (ys * ys + c) % n
        g = gcd(abs(x - ys), n)
    if g != n:
      return g
    c += 1

def factor(n, d):
  if n == 1:
    return
  if prime(n):
    d[n] = d.get(n, 0) + 1
    return
  r = isqrt(n)
  if r * r == n:
    factor(r, d)
    factor(r, d)
    return
  f = rho(n)
  factor(f, d)
  factor(n // f, d)

def sigma(x):
  d = {}
  for p in primes:
    if p * p > x:
      break
    while x % p == 0:
      d[p] = d.get(p, 0) + 1
      x //= p
  if x > 1:
    factor(x, d)
  t = 1
  for p, e in d.items():
    t *= (p ** (e + 1) - 1) // (p - 1)
  return t

src = environ.get("MAKEFUN_INPUT_DIR", "/input")
dst = environ.get("MAKEFUN_OUTPUT_DIR", "/output")
name = listdir(src)[0]
with open(f"{src}/{name}") as f:
  data = list(map(int, f.read().split()))
cache, lines = {}, []
for x in data[1:1 + data[0]]:
  if x not in cache:
    cache[x] = sigma(x)
  lines.append(str(cache[x]))
with open(f"{dst}/{name[:-3]}.out", "w") as f:
  f.write("\n".join(lines) + "\n")
