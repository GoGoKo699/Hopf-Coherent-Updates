"""Enclose the live threshold and a 512-marker obstruction with integers.

All lower bounds round down, all upper bounds round up. An interval (lo, hi)
represents the closed interval [lo / SCALE, hi / SCALE]. Use python without -O.
"""
from math import factorial, isqrt

if not __debug__:
    raise RuntimeError("Run without -O to enable the assertions.")

SCALE = 10**52
ZERO = (0, 0)
ONE = (SCALE, SCALE)
M = 512


def rational(numerator, denominator):
    value = numerator * SCALE
    return value // denominator, -(-value // denominator)


def plus(a, b):
    return a[0] + b[0], a[1] + b[1]


def negate(a):
    return -a[1], -a[0]


def times(a, b):
    products = [x*y for x in a for y in b]
    return min(products) // SCALE, -(-max(products) // SCALE)


def root(a):
    assert a[0] >= 0
    return isqrt(a[0] * SCALE), isqrt(a[1] * SCALE) + 1


def ratio(a, b):
    assert b[0] > 0
    reciprocal = SCALE**2 // b[1], -(-SCALE**2 // b[0])
    return times(a, reciprocal)


def trig(x, sine):
    """Taylor polynomial of degree at most 46, with a Lagrange remainder."""
    assert -2*SCALE <= x[0] <= x[1] <= 2*SCALE
    power = ONE
    result = ZERO
    for degree in range(47):
        if degree % 2 == int(sine):
            coefficient = rational((-1)**(degree // 2), factorial(degree))
            result = plus(result, times(power, coefficient))
        power = times(x, power)
    bound = rational(2**47, factorial(47))[1]
    return plus(result, (-bound, bound))


def arctan(x):
    """Alternating series through degree 79, adding a positive tail bound."""
    assert 0 <= x[0] <= x[1] <= SCALE//5
    square = times(x, x)
    power, result = x, ZERO
    for k in range(40):
        result = plus(result, times(power, rational((-1)**k, 2*k+1)))
        power = times(power, square)
    return plus(result, (0, rational(1, 81*5**81)[1]))


def critical(b):
    """At the stationary point, return z and the phase residual."""
    t = ratio(trig(b, True), trig(b, False))
    t2 = times(t, t)
    z2 = ratio(times(b, times(t2, t2)), plus(plus(t, times(t2, t)), negate(b)))
    z = root(z2)
    half_pi = plus(times(rational(8, 1), arctan(rational(1, 5))),
                   times(rational(-2, 1), arctan(rational(1, 239))))
    weak = ratio(plus(rational(1, 256), negate(times(b, b))), z)
    phase = plus(weak, arctan(ratio(t2, z)))
    return z, plus(phase, negate(plus(half_pi, arctan(z))))


def threshold():
    # z(b) increases. The maximized residual decreases in z. Each b
    # below is in the interior of the phase maximization interval.
    digits = 28669673223483735835847758
    lo = rational(digits, 10**28)
    hi = rational(digits+1, 10**28)
    left, f_left = critical(lo)
    right, f_right = critical(hi)
    assert f_left[0] > 0 > f_right[1]
    z = (left[0], right[1])
    chord = ratio(times(rational(2, 1), z), root(plus(ONE, times(z, z))))
    assert chord[0] > rational(496572762383670189, 10**20)[1]
    assert chord[1] < rational(496572762383670190, 10**20)[0]
    print("Critical error between 0.00496572762383670189 and 0.00496572762383670190")


def plane_limit():
    # p is exactly antisymmetric on paired positions, orthogonal to the
    # uniform marker vector. It has zero root component.
    k = rational(31465583863, 10**10)
    first = [trig(times(k, rational(2*j+1-M, 2*M)), True)
             for j in range(M//2)]
    p = first + [negate(x) for x in reversed(first)]
    length2 = ZERO
    for x in p:
        length2 = plus(length2, times(x, x))
    angle = root(rational(1, 64*M))
    c, s = trig(angle, False), trig(angle, True)
    anchor = ZERO
    distance2 = ZERO
    for x in p:
        y = plus(negate(times(s, anchor)), times(c, x))
        anchor = plus(times(c, anchor), times(s, x))
        difference = plus(y, negate(x))
        distance2 = plus(distance2, times(difference, difference))
    distance2 = plus(distance2, times(anchor, anchor))
    low, high = root(ratio(distance2, length2))
    assert low * 10**11 > SCALE * 496573721
    assert high * 10**11 < SCALE * 496573722
    print("512-marker deviation between 0.00496573721 and 0.00496573722")


if __name__ == "__main__":
    threshold()
    plane_limit()
