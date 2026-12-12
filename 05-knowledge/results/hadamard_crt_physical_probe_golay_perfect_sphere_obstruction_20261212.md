# The Golay sphere is perfect for parity queries, but not for physical phase probes

The [forced singleton test at two lies](hadamard_crt_subcube_two_liars_imperfect_sphere_at_78_20261212.md) extends to any perfect sphere. In particular 12 phase bits with three lies require **at least 24** physical CRT triple probes, even though the binary sphere bound is 23 and the [binary Golay code](https://forohistorico.coit.es/index.php/biblioteca/articulos-seminales/item/notes-on-digital-coding) attains 23 using unrestricted parity queries. This is a difference in what can be read, not in the number of labels or the noise model.

## General perfect-sphere test

Suppose Σ_(l=0)^k binom(q,l)=2^(q−r) and q−1≥2k. After i singleton observations, put t=q−i and u=r−i. Each candidate with l disagreements in those i coordinates has k−l lies left; the remaining u bits are free. A subcube query fixes b unread coordinates and j read coordinates. If it disagrees on d of those j, the marginal contribution to the yes transcript capacity, beyond the default all-no assignment, is
```
     2^(u−b) Σ_l binom(i−j,l−d) binom(t−1,k−l)
       = 2^(u−b) binom(q−1−j,k−d).
```
For d>k the contribution is zero. The total marginal weight is 2^u binom(q−1,k). Sphere equality forces the query to give exactly half of it. Since q−1≥2k, the combinatorial factor cannot exceed binom(q−1,k), attaining equality only for j=d=0. So b≥2 is forbidden and b=1 forces one new singleton read. The only alternative is b=0 with binom(q−1−j,k−d)=½binom(q−1,k). If that half-binomial does not occur anywhere in the indicated range, every optimal query must read a new physical bit. After all r bits have been read the required balanced move is unavailable. This is a deterministic obstruction and hence also excludes randomized exact guarantees by fixing any seed that succeeds on the finite task.

For the Golay instance q=23,r=12,k=3, the sphere is exactly filled: 1+23+253+1771=2048=2^11. The necessary half-binomial is binom(22,3)/2=770. With d≥1 the term is at most binom(22,2)=231, while for d=0 it jumps from binom(17,3)=680 to binom(18,3)=816. Thus the test applies. A generator matrix of the classical [23,12,7] binary Golay code, viewed as 23 parity questions on the 12 unknown phase bits, does tolerate every three lies and reaches the bound in the unrestricted probe model. The supported physical probes are subcube conjunctions, not those parities. No exact 24-probe physical construction is claimed here.
