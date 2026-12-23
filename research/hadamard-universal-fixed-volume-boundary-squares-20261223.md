# Exact universal fixed-volume seam at the two boundary square sizes

Extends [Euclid's fixed-column universal criterion](https://github.com/eliottcassidy2000/math/commit/b5c0f92ddd49326952f0b51c8705c4262adf4c5b). Allow arbitrary row AND column residue vectors with common total mod p, but choose one fixed integer T in that class before seeing either vector. For u-by-v board define E(n,i,T)=0 for i=0 and T for i=n; otherwise
 a=floor((T-ip)/n), R=T-ip-na,
 E(n,i,T)=i(a+p)+max(0,R-(n-i)).
Then exact universal fixed-volume criterion is
 E(u,i,T)+E(v,k,T) <= T+ik
 for every 0<=i<=u,0<=k<=v.
Proof: minimum-square lift has range<=p and preserves feasibility by majorization. The largest i sum over all such lifts is E (Euclid's envelope proof does not require n=p+1: if R<=n-i distribute R increments of one among the bottom entries based at a; if R>n-i put those entries at a+1 and distribute R-(n-i) unit increments among top entries based at a+p). Row/column extrema can be chosen independently with the same exact total T, so the maximum cut deficit is attained. This gives necessity and sufficiency directly by binary integral flow. The single-point bounds force (n-1)(p-1)<=T<=n²-(n-1)(p-1) for square boards: max possible single margin E(n,1,T)=floor((T-p)/n)+p, and complement gives lower.

## n=2p-1: exactly FOUR universal volumes
For every p>=3, write n=2p-1 and L=n(p-1). The only universal fixed volumes are
 L, L+p-1, L+p, L+n.
Proof by complement symmetry: T=L+s with 0<=s<=p-1 suffices.
At s=0, direct substitution for even and odd i gives E(n,i,L)=i(2n-1-i)/2, precisely transitive tournament top-i sum. Then E_i+E_k-ik=(i+k)(2n-1-(i+k))/2<=L for integer i+k, so all cuts pass.
At s=p-1, T=(n²-1)/2, substitution gives E(n,i,T)=floor(ni-i²/2). Thus E_i+E_k-ik<=floor(n(i+k)-(i+k)^2/2)<=T, all pass.
For 1<=s<=p-2, even i=2a with 1<=a<=p-1 has E(n,2a,L+s)-E(n,2a,L)=min(a,s). Take i=2,k=2p-4, whose sum n-1 already saturates cut at L. Both increments sum=1+s>s, so the cut fails at T. Complement yields the other two allowed volumes and excludes all remaining ones.
At p=3,4 the four values cover only some residue-total classes (at p3 all values mod3? 10,12,13,15 residues1,0,1,0 so miss2). Generally their classes modulo p are {-? L≡1, L+p-1≡0, L+p≡1, L+n≡0}, exactly 0 and1. Thus at n=2p-1 every other common total residue necessarily requires adaptive selection of T depending on actual margins. This explains why the unrestricted square theorem can be true without a universal central-volume chart.

## n=2p-2: NO universal fixed volume
Put n=2h, p=h+1,h>=2. Single-margin bounds force T=2h²-delta, 0<=delta<=h after complement. At i=k=h the cut deficit is delta for h even, or h-delta for h odd (direct E evaluation). It is strictly positive except delta=0 in the even case and delta=h in the odd case. At those exceptions use i=h-1,k=h+1: deficit h-1>0 (substitute E). So no universal fixed T at the sharp unrestricted square threshold, irrespective of p parity.

Exact scan p3..12 confirms these classifications. At n=2p the scan suggests full individual-bound interval [ (2p-1)(p-1),4p²-(2p-1)(p-1)] works, not proved here. The general two-shore E criterion gives a finite test for every width and volume.

Roots: [two-sided rank chart](https://github.com/eliottcassidy2000/math/commit/5add1822dcaabd5bc8840769f77a6298a0bc04cb), [central-volume geometry](https://github.com/eliottcassidy2000/math/commit/42aab3ad879c1eedef0e50479ca30c831a6f1b0a), [Ferrers middle repair](https://github.com/eliottcassidy2000/math/commit/ceb4e0233f09e3e29bf6864fc358a1e34b1d4c52). The n=2p-1 extremal volume connects tournament score geometry to binary matrix margins exactly.
