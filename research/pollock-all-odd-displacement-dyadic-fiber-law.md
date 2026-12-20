# Exact dyadic fibers of every all-odd Pollock displacement

[Hadamard's anisotropic valuation](https://github.com/eliottcassidy2000/math/blob/d42801c23d2c8d75e544ccf93827af7eebe4a200/research/hadamard-pollock-all-odd-displacement-anisotropic-at-two.md) supplies the necessary even-depth condition. It is also sufficient locally, with a uniform exact fiber size independent of which even valuation occurs.

Fix w=(a,b,c) with a,b,c odd, and put L={u in Z_2³:w·u=0}. Use free coordinates x=u_1, y=u_2, u_3=-(ax+by)/c. Then Q_w(x,y) is a binary quadratic polynomial reducing modulo two to x²+xy+y². It takes value one on the three primitive points of F2²; its gradient is (y,x) modulo two, nonzero at all those points.

At precision 2^k, k>=1, the number of input pairs for Q_w(x,y) in each fixed target residue z is
```
z=0:                               2^(2 floor(k/2));
z nonzero of even valuation:       3 * 2^(k-1);
z nonzero of odd valuation:        0.
```
For an odd target, each of the three primitive mod-two solutions has exactly two lifts at each bit: expansion of Q at an increment 2^j times a binary vector gives one nonzero linear equation on that vector. For a target of valuation 2s<k, the valuation theorem forces both coordinates to have common depth s. Divide by 2^s, solve the odd target at precision k-2s, then give each coordinate s extra unused bits. The factors cancel the dependence on s. To land on zero mod 2^k requires common depth at least ceil(k/2), giving the first line.

Equivalently, on the free Haar-uniform midpoint plane the pushforward by Q_w has density 3/2 with respect to Haar measure on the set of nonzero values of even valuation, and is zero elsewhere, with no atom at zero. The union of even-valuation annuli has Haar mass 2/3. For the actual all-odd displacement, use v=2u so C(v)=abc+4Q_w(u); at precision 2^K for K>=3 subtract abc, require divisibility by four, and apply the table at k=K-2. In particular all residues with distance of finite even valuation >=2 occur, not just the previously noted primitive residue abc+4 modulo eight.

These are not merely formal rational vectors: every such finite dyadic residue of the plane lifts to an integer vector satisfying w·u=0. Divide (a,b,c) by its odd gcd, choose an integral Bezout vector of dot product one, and correct an arbitrary integer lift by a multiple of 2^k along that vector. The entire plane coset can then avoid the finitely many equal-absolute-axis hyperplanes, none of which contains the two-dimensional plane. Thus genuine positive distinct four-slot exchanges realize every allowed finite residue after common translation. Exact integer magnitudes still require a global argument; this local fiber theorem is not Pollock summand coverage.
