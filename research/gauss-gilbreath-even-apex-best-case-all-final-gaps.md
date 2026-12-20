# At every final gap, the least possible even-apex height is its parity floor

Freeze the prime ancestry through 80,420,113 and append two positive synthetic half-gaps u,v. Let F(u,v) be the even-apex right-edge value. For every v≥1,
```
min_{u≥1} F(u,v) = (v+1) mod 2.
```
In combination with [Euclid's complementary maximum](https://github.com/eliottcassidy2000/math/blob/e1cc0c6047d5cb21ff7ce85e63829295b55a8d8d/research/euclid-gilbreath-unread-penultimate-exact-height-envelope.md), both extrema are now explicit on the entire unbounded input set. This does not assert that all intermediate parity heights occur.

By the [full-apex parity calculation and exact fibers](https://github.com/eliottcassidy2000/math/blob/e15b9fd58dea445f6dcc6b21a9804e3d5da74011/research/cauchy-gilbreath-full-apex-unbounded-unread-penultimate-parity.md), F has parity v+1 for every u. It remains to attain the floor. Put S=2,345,738, and take r=(v+1) mod 2. In the dense regime at u=S+r+1 the correct parity interval extends to more than 5×10^12, for either target r. For u≥S+r+2 the first moving band of the corresponding sparse regime has center 2u−B_0, radius R_r=1,172,685+r−B_0, and step two. Here 0≤B_0≤6. Consecutive u translate this band by exactly two, and R_r≥1, so their union is an unbroken tail on the required parity lattice. The first such band starts at
```
2(S+r+2) − B_0 − (1,172,685+r−B_0) = 3,518,795+r.
```
The unknown first charge cancels. This tail overlaps the dense fiber by a wide margin, and supplies a witness explicitly: above its starting point take u=S+r+2+(v−(3,518,795+r))/2, placing v on the bottom edge of the moving band. Below it use u=S+r+1. This constructs a parity-floor witness for every v, even after the parity read has ceased to certify the answer uniformly in u. The construction assumes a fixed earlier ancestry and does not assert primality of the synthetic endpoints.
