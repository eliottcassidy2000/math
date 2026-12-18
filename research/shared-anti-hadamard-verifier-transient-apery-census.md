# Exact transient census of the shared anti-Hadamard verifier

The [shared-frame construction](https://github.com/eliottcassidy2000/math/blob/55fcd9901572cbd7b84a7b83947a3784e72bb797/research/shared-anti-hadamard-verifier-sharp-onset.md) has exact-cost levels E=<q,q+1,…,q+D>. Its conductor measures the last failure of permanent exactness. The entire transient can also be read exactly without enumerating any covers.

For a residue r=0,…,q−1 modulo q, its least exact level is
```
w_r = q ceil(r/D)+r.
```
Indeed the interval description writes any exact level as qm+s with 0≤s≤Dm. In residue r, s=r+jq for an integer j≥0, and increasing j cannot lower the least possible value. At j=0, take m=ceil(r/D). Since adding q preserves membership, the missing levels in that residue are precisely r,r+q,…,r+q(ceil(r/D)−1), with residue zero empty. For a=ceil((q−1)/D), the number G of missing positive levels is therefore
```
G = sum_(r=1)^(q−1) ceil(r/D)
  = a(q−1) − D a(a−1)/2.
```
Equivalently the consecutive gaps have lengths q−1, q−1−D, …, q−1−D(a−1), stopping just before zero or below. The largest missing level is qa−1, consistent with conductor qa. This also gives the full finite missing-level generating polynomial by summing z^r(1−z^(q ceil(r/D)))/(1−z^q). No claim is made about the height of the positive defect at a missing level.

In the actual frame q/D=(1+Σ w_i)/2 grows superexponentially with the number of predicates (here w_i denotes a coordinate of the frame vector, not the residue minimum). Hence a→∞ and G/(qa)→1/2. The construction has not just one superexponentially late offending level: asymptotically half the positive levels before permanent stabilization still have strictly positive defect. This counts exceptional thresholds, not rival supports or absolute-shtuka sections.
