#!/usr/bin/env python3
"""Check numerical margins in Appendix C with integers and fractions.

These are checks on constants in the proof, conditional on its inequalities.
No trees are constructed. Monotonicity and the analytic estimates themselves
remain written arguments. A ceiling of m=8192 below is only a test range.
"""

from fractions import Fraction as F


def order():
    # For h >= 1024, E <= 3*2^(-h/3) <= h^-2. Test the first h and ratio.
    h = 1024
    assert (3*h**2)**3 <= 2**h and (h+1)**6 < 2*h**6
    assert 2 + F(3, h**2) < F(9, 4)
    assert F(h-1, 2*h) >= F(4, 9)
    assert F(3, 2)*80 + F(2, h) <= 121
    # Squares of the coefficients after averaging over at least h/2 scales.
    assert 4**2 * 2 * F(9, 4) * 2 == 12**2
    assert 3**2 * 2 * 4 * 2 == 12**2
    assert 24**2 * F(121, 32) < (80-32-1)**2
    assert 24**2 * F(121, 32) > (79-32-1)**2  # rounding down would fail
    L = 2**20
    assert F(64, L) <= 1 and L//8 >= F(L, 9)
    assert L//8 >= 7 and F(128, 127) < F(101, 100)
    assert 2 + F(16, L) < F(201, 100)
    assert F(201, 100)*(1+F(101, 100)*3*80) + 4 < 512
    print("Order bounds passed for C = 80 and C0 = 512.")


def costs():
    # Use 2 < e < 3 and 1 < p <= 2.
    delta_inv = 4*3*8**4
    assert delta_inv < 2**16 and (1+delta_inv)*delta_inv < 2**33
    assert 2*(16**2*2**33) == 2**42
    assert 2*(16**2*2**33)**2 == 2**83
    assert 3**2 * 2**83 * 5 * 2 * 4 <= 2**92
    assert 3**2 * 6**2 < 2**9
    # 1/sqrt(2) < 3/4, so the transfer costs strictly less than 32.
    assert F(1, 2) < F(3, 4)**2 and 2*(1+3)/(1-F(3, 4)) == 32
    # 1+8L <= 2^(L/4) from L=512 on. The log derivative is <= 1/L
    # on the left and log(2)/4 >= 1/8 on the right.
    L = 512
    assert (1+8*L)**4 <= 2**L and F(1, L) < F(1, 8)
    # Seven rows. Partial bins obey -(p-1)L <= -128 since L >= m.
    # H, tails and centers use the L floor. Tail and (ii),(iii) use
    # half the displayed exponent, because their bounds are square roots.
    m = 128
    assert 1+2*m < 2**(m-119) and (1+2*(m+1)) < 2*(1+2*m)
    assert L//2 >= 119
    rows = [(2, -128), (3, -5*L//4), (2, F(93-L//4, 2)), (1, 9-L),
            (2, 43-128), (2, F(94-m, 2)), (2, F(93+1-119, 2))]
    assert all(power <= -12 for _, power in rows)
    copies = sum(count for count, _ in rows)
    assert copies == 14 and F(copies**2, 2**12) < F(1, 2)
    print("Seven moment bounds passed. Aggregate at most", F(copies**2, 2**12))


def interval():
    # For each possible ceiling cell, 128/m <= p-1. Thus q <= 1 + m/128.
    for m in range(128, 8193):
        assert 1 + F(m, 128) <= m
        log_L = 18 + 6*m
        assert 2*9 - log_L == -6*m  # square the occupation bound
        assert log_L >= 20 and log_L >= m.bit_length()
    # With eps = 1, all logarithms of 1+eps equal 1. Test the exact
    # identities for theta0 and sigma without ever constructing b = 2^L.
    for p in (F(2), F(7, 4), F(3, 2), F(19, 13), F(21, 20)):
        u = 128/(p-1)
        m = -(-u.numerator // u.denominator)
        L = 2**(18+6*m)
        sigma = 1/(2*p*L)
        log_K = (5+6*L)/p
        theta = 1/log_K
        assert 0 < sigma < (p-1)/p and 0 < theta < 1
        assert p*sigma*L == F(1, 2)
        assert sigma*theta == F(1, 2*L*(5+6*L)) > F(1, 16*L**2)
        if p == 2:
            assert L == 2**786 and sigma == F(1, 2**788)
            assert sigma*theta > F(1, 2**1576)
    print("Parameter bounds passed on 8065 ceiling cells and five exact choices of p.")
    print("At p=2, log2(b)=2^786, sigma=2^(-788). No sharpness is inferred.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for these checks")
    order()
    costs()
    interval()
