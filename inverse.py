"""Exact inverse of sigma_3 at the constructed bound, using Python integers."""
from math import gcd, isqrt, lcm, prod

TARGET_FACTORS = {2:10, 3:8, 7:4, 13:2, 19:2, 31:2, 37:1, 43:1,
                  79:1, 103:1, 523:1, 1063:1}
TARGET = prod(p**e for p,e in TARGET_FACTORS.items())

def is_prime(n):
    if n < 2 or n % 2 == 0:
        return n == 2
    return all(n%p for p in range(3,isqrt(n)+1,2))

def sigma(n):
    d = 2
    answer = 1
    while d*d <= n:
        if n%d == 0:
            geometric = 1
            while n%d == 0:
                geometric = 1+d**3*geometric
                n //= d
            answer *= geometric
        d = 3 if d==2 else d+2
    return answer*(1+n**3) if n>1 else answer

def divisors(factors):
    result = [1]
    for p,exponent in factors.items():
        result = [d*p**e for d in result for e in range(exponent+1)]
    return result

def root(n,k):
    lo,hi = 0,1 << ((n.bit_length()+k-1)//k)
    while hi-lo > 1:
        mid = (lo+hi)//2
        if mid**k <= n:
            lo = mid
        else:
            hi = mid
    return hi if hi**k<=n else lo

def prime_sieve(end):
    marks = bytearray([1])*(end+1)
    marks[:2] = b'\0\0'
    for p in range(2,isqrt(end)+1):
        if marks[p]:
            marks[p*p::p] = bytes((end-p*p)//p+1)
    return [p for p in range(2,end+1) if marks[p]]

def all_preimages():
    assert all(is_prime(p) for p in TARGET_FACTORS)
    blocks = []
    # Exponent one: p+1 divides p^3+1. The exact cube bound avoids
    # a primality test on a large divisor unlikely to furnish a block.
    prime_limit = root(TARGET,3)
    for d in divisors(TARGET_FACTORS):
        p = d-1
        if 2<=p<=prime_limit and TARGET%(p**3+1)==0 and is_prime(p):
            blocks.append((p,p,p**3+1))
    for p in prime_sieve(root(TARGET,6)):
        power = p*p
        geometric = 1+p**3+p**6
        while geometric<=TARGET:
            if TARGET%geometric==0:
                blocks.append((p,power,geometric))
            power *= p
            geometric = 1+p**3*geometric
    def combine(rest,last_prime):
        if rest==1:
            yield 1
        for p,power,geometric in blocks:
            if p>last_prime and rest%geometric==0:
                for cofactor in combine(rest//geometric,p):
                    yield power*cofactor
    return sorted(blocks), sorted(combine(TARGET,0))

def verify():
    a,b,c,d = 184926,194315,291741,295301
    common = lcm(a,c)
    constructed = sorted([common,b*(common//a),d*(common//c)])
    assert gcd(a,c)==3 and sigma(a)==sigma(b) and sigma(c)==sigma(d)
    assert TARGET == sigma(a)*sigma(c)//28 and sigma(a)*sigma(c)%28==0
    assert all(sigma(x)==TARGET for x in constructed)
    blocks,actual = all_preimages()
    assert actual==constructed and len(set(actual))==3
    print('target',TARGET,'blocks',len(blocks),'solutions',*actual)
    return actual

if __name__ == '__main__':
    verify()

