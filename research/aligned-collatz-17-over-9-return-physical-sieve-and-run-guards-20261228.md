# Aligned 17/9 macro return: exact positive-seed exclusion through 8^32 and moving-height guards

Consider paired aligned admissible states x=9z, y=17z, with positive integer z. The elementary map is T(x)=(9x+ε)/8 where ε∈{0,1} makes the numerator divisible by 8. At each common return the paired carry forces one of two macro branches:
A(z)=9z/8 (z≡0 mod 8), length 1, bits (0,0);
B(z)=(81z+1)/64 (z≡15 mod 64), length 2, words (10,11).
Indeed write c=17x−9y; from c=0, simultaneous ε=η=0 keeps c=0; simultaneous ε=η=1 yields c=1, subsequently only ε=0,η=1 returns c to 0. The 17/9 return condition and the actual divisibility guards are exact. No other branch is possible. In particular the paired process on positive z survives indefinitely iff this partial macro map survives indefinitely.

**Finite theorem.** No positive z≤8^32=79,228,162,514,264,337,593,543,950,336 survives this macro system indefinitely. This is an actual positive-integer certificate, not merely a finite abstract carry graph; the universal 17/9 obstruction remains open.

## Cylinder lift and singleton replay
After a legal macro prefix of elementary length L, every input lies in one residue r mod m=8^L, 0≤r<m. Its return value is u+a t with input r+mt, a=9^L and u the exact return of r. The next A edge requires u+a t≡0 (mod 8), B edge requires u+a t≡15 (mod 64); a is invertible for both. Take least nonnegative t₀ solving the constraint; update r'=r+mt₀, m'=8^s m, a'=9^s a, u'=A(u+a t₀) or B(u+a t₀), s=1 or2. Every possible return word is visited, no arithmetic rounding. For positive seeds ≤H prune r>H or r=0 and m>H. Once m>H and r>0 survives that pruning, exactly one candidate remains; test its actual return trajectory until it fails, or record it unresolved if the prescribed safety limit is hit. Zero is never counted.

Exact outputs (depths measured in elementary steps at the last complete macro return, not including any unfinished final pair step):
```
{"D":16,"H":"281474976710656","nodes":8361,"leaves":353,"deep":21,"seed":"236538067249088","maxZ":"280797673269071","unresolved":[],"levels":{"17":286,"18":56,"19":9,"20":1,"21":1}}
{"D":24,"H":"4722366482869645213696","nodes":392835,"leaves":16382,"deep":31,"seed":"1037730094210341427136","maxZ":"4722047722857578387392","unresolved":[],"levels":{"25":13022,"26":2643,"27":572,"28":111,"29":28,"30":4,"31":2}}
{"D":28,"H":"19342813113834066795298816","nodes":2692537,"leaves":111916,"deep":37,"seed":"932782940094536074919936","maxZ":"19342170933308377718849536","unresolved":[],"levels":{"29":89281,"30":18042,"31":3679,"32":736,"33":147,"34":26,"35":3,"36":1,"37":1}}
{"D":32,"H":"79228162514264337593543950336","nodes":18454929,"leaves":768106,"deep":41,"seed":"74695113944838521871014159032","maxZ":"79228161451899554510540566528","unresolved":[],"levels":{"33":612994,"34":123691,"35":25044,"36":5108,"37":1012,"38":208,"39":37,"40":9,"41":3}}
```
At H=8^32 the algorithm visited 18,454,929 prefixes and 768,106 singleton positive seeds. Every singleton failed by elementary depth 41 and none was unresolved. Prefixes pruned before reaching the singleton stage contain no permitted seed (or no longer admissible prefix). The finite macro proof does not depend on a heuristic extrapolation. Reproducible code:
```javascript
function sieve(D){const H=8n**BigInt(D),inv=[];for(let a=1;a<64;a+=2)for(let b=1;b<64;b+=2)if(a*b%64===1)inv[a]=b;let nodes=0,leaves=0,deep=-1,seed=null,unresolved=[],levels={},maxZ=0n;function walk(r,m,a,u,L){nodes++;if(r>H||(r===0n&&m>H))return;if(m>H){leaves++;if(r>maxZ)maxZ=r;let w=u,t=L;for(let j=0;j<2000;j++){if(w%8n===0n){w=9n*w/8n;t++}else if(w%64n===15n){w=(81n*w+1n)/64n;t+=2}else{levels[t]=(levels[t]||0)+1;if(t>deep){deep=t;seed=r}return}}unresolved.push([String(r),t]);return}let ai=BigInt(inv[Number(a%64n)]);for(let [s,b] of [[1,0n],[2,15n]]){let B=s===1?8n:64n, t=((b-u)*ai%B+B)%B,rr=r+t*m,uu=u+a*t;if(s===1)walk(rr,m*8n,a*9n,9n*uu/8n,L+1);else walk(rr,m*64n,a*81n,(81n*uu+1n)/64n,L+2)}}walk(0n,1n,1n,0n,0);return {D,H:String(H),nodes,leaves,deep,seed:String(seed),maxZ:String(maxZ),unresolved,levels}}
for(let D of [16,24,28,32]){let a=sieve(D);console.log(a);}
```

## Structural moving-height test and remaining barrier
A block of a consecutive A branches needs 8^a|z, and b consecutive B branches needs 64^b|(17z+1), because 17B(z)+1=(81/64)(17z+1). Thus a≤log_8 z and b≤log_64(17z+1) for positive integer z. In particular no eventual constant macro letter is possible. At elementary depth L, z_L≤(9/8)^L (z₀+1/17), since multiplying by (8/9)^L makes each B increment 1/81 times the geometric factor at its preceding return and the maximal tail consists entirely of two-step B increments. More explicitly its total normalized correction ≤Σ_{j≥0} (64/81)^j/81=1/17. Each bound on a or b grows at most linearly in the elapsed elementary depth; this forces repeated switching, not a uniform bounded return count or contradiction.

There is an exact additive companion: 8z,9z,17z all survive if 9z and 17z do, since T(8z)=9z; 8z+9z=17z. Under A the three one-step digits are 0,0,0; under B their two-step words are 01,10,11, so no additive carry appears in these paired words. This is an actual shared sidecar, not coincidence of residues and not an obstruction by itself.

The real normalized limit θ exists if an infinite branch exists. At every return depth L, 0≤θ(9/8)^L−z_L≤1/17; at the single intermediate time of a B block the fractional part lies in [7/8,16/17], since z_L≡7 mod8. Thus a hypothetical positive survivor gives a real rational-base orbit constrained to these two arcs, with the marked return state. It remains necessary to prove that an integer start cannot realize such an infinite path, rather than just count its sparse cylinders.

## Source-pinned bridges
[Aligned integer multiplier sieve](https://github.com/eliottcassidy2000/math/commit/42eecd2baf59f5f2b03fa7d8c7abe3ce61093272) shows why a carry path does not certify a positive trajectory; [two carry thresholds](https://github.com/eliottcassidy2000/math/commit/69348cfee340591a5e0c1dfc9a14dfa448c1d635) keeps normalized arithmetic and residue cutoffs distinct. [Fractional-base fibers](https://github.com/eliottcassidy2000/math/commit/667096e303b485bff4861a4d8849595133dbc354) separates words from actual representatives. [Primary aligned context](https://rstation.ai/problems/collatz/papers/409). The two-sided cylinder logic, run guards and positive singleton replay are separate receipts. Ordinary Collatz remains open.
