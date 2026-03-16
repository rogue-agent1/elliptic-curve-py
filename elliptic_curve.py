#!/usr/bin/env python3
"""Elliptic curve over Fp — point addition, scalar multiplication."""

class EC:
    def __init__(self, a, b, p):
        self.a, self.b, self.p = a, b, p
    def add(self, P, Q):
        if P is None: return Q
        if Q is None: return P
        x1,y1 = P; x2,y2 = Q; p = self.p
        if x1 == x2 and (y1+y2)%p == 0: return None
        if P == Q:
            lam = (3*x1*x1+self.a)*pow(2*y1,-1,p)%p
        else:
            lam = (y2-y1)*pow(x2-x1,-1,p)%p
        x3 = (lam*lam-x1-x2)%p; y3 = (lam*(x1-x3)-y1)%p
        return (x3, y3)
    def mul(self, k, P):
        R = None
        while k > 0:
            if k & 1: R = self.add(R, P)
            P = self.add(P, P); k >>= 1
        return R

def main():
    ec = EC(2, 3, 97)  # y² = x³ + 2x + 3 mod 97
    P = (3, 6)
    print(f"2P = {ec.mul(2, P)}")
    print(f"5P = {ec.mul(5, P)}")

if __name__ == "__main__": main()
