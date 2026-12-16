# The two signed Collatz tables share an integral three-band seam

The oriented table picture can use one distinct odd modulus per signed source. For n>0 use M_s(n)=4n+s, where s=+1 is ordinary Collatz and s=-1 is the 3n-1 map. Use M=1 at the shared zero. The full (not shortcut) arrow has target
```
M' = (M+s)/2       for n even,
M' = 3M+2s         for n odd.
```
Thus the 3n-1 rail starts with 3 -> 7, 7 -> 3, 11 -> 31, 15 -> 7 as labeled table arrows; their integer coordinates are 1 -> 2, 2 -> 1, 3 -> 8, 4 -> 2. Ordinary Collatz's known 1 -> 4 -> 2 -> 1 cycle has labels 5 -> 17 -> 9 -> 5 on its 1 mod 4 rail. Its companion table sizes at those same integer sites are 3,15,7; those are not that rail's arc labels and do not assert uniqueness of its cycle.

For every nonzero arc, gcd(M,M')=1, since M is odd and the two arrow relations have constants s and 2s. The same holds for the opposite rails' tables at one n: their moduli differ by 2. Consequently there is no common nontrivial ring quotient for those pairs. There is instead a canonical marked overlap: for the same coordinates x,y in the smaller table, keep the two residues of the same integer xy. Their CRT lift recovers xy exactly, since 0<=xy<min(M,M')²<=MM'. The square is glued through its marked integer cells, not by identifying wrapped residues.

## Short seam: exact bands and densities

Set m=4n-1 and compare m to m+2 in the common square 0<=x,y<m. Write xy=mq+r, 0<=r<m. The larger table displays (r-2q) mod (m+2), and its quotient is q-D where
```
D=0 if r-2q >= 0;
D=1 if -(m+2) <= r-2q < 0;
D=2 if r-2q < -(m+2).
```
These are all the possibilities since q<m. The uncorrected residues agree if and only if xy<m: equality gives mq=(m+2)q', hence both products of quotients must be equal multiples of m(m+2), strictly above the possible range except zero. This distinguishes the exact agreement region from the much larger region with unchanged quotient.

As m grows along the 3 mod 4 side, the proportions of bands 0,1,2 converge respectively to
```
3/8 + (log 2)/4,    3/4 - (log 2)/2,    -1/8 + (log 2)/4.
```
In the **centered 1/8 wedge**, 1<=x<=y<=(m-1)/2, the second wrap never occurs, and the no-wrap and one-wrap proportions converge to **7/8 and 1/8**. These are densities over table cells, not along a selected Collatz orbit.

To prove the limits, the triple (x/m,y/m,(xy mod m)/m) tends to uniform measure on [0,1]^3. For each fixed nonzero Fourier index h in the third coordinate and integer intervals I,J in the first two, Cauchy–Schwarz followed by complete additive-character orthogonality bounds the squared rectangle sum by
```
|J| m * #{ (x,x') in I² : h(x-x') = 0 mod m }
 <= m^3 gcd(h,m).
```
This gives o(m²) for every fixed h; approximate the third-coordinate interval by finite trigonometric polynomials and use rectangles to obtain uniform measure. The argument holds through composite moduli. Since q/m=xy/m²+O(1/m), the normalized wrap thresholds become R=2UV and R=2UV-1, with U,V,R independent uniform parameters; their boundary surfaces have measure zero. For the full square z=UV has density -log z, and the probabilities of bands zero and two are integrals of (1-2z)_+ and (2z-1)_+ against this density. In the wedge condition on 0<U<V<1/2. The event of one wrap has conditional probability 2UV given U,V; by swap symmetry its mean is twice the mean of UV on the half-scale square, giving 1/8. No two-wrap cell is possible even at finite m because xy<=((m-1)/2)².

For a fixed marked product xy, every modulus-to-modulus quotient difference is a potential difference. Its sum around a closed route is zero. So a count of these seam colors alone cannot supply a cycle obstruction: an orbit-based descent argument has to specify how the marked cells themselves move. Keeping the coordinates and the exact residue pair is a starting point here, not a solution of Collatz.

## Archive sources and transfers

- [Prime-layer cuts for multiclock phases](https://github.com/eliottcassidy2000/math/commit/9f052ff5326c397f2ad4acab752b682d805f5923): the common gcd layer is trivial on these arcs, so the integral product rather than a shared residue phase mediates transport.
- [Quartic edit bands](https://github.com/eliottcassidy2000/math/commit/1020290c773140d35b856b52127bd799516b55da): the band index and exact distance are distinct; here band zero can hide nonzero residue movement even though both quotients agree.
- [Fermat/Bott marked clock](https://github.com/eliottcassidy2000/math/commit/8ee13e71f68aed5d2cf78c50dd4e42897061bfed): preserving an abstract return is weaker than keeping its integral coordinate. The potential cancellation above is exactly the limit of the unmarked version.
