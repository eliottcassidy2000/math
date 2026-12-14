# Collatz 27 and 127: two signed cubes, three-way interference, and Rule 90 overlap

This joins the [actual-wall one-gate and interaction lattice](https://github.com/eliottcassidy2000/math/blob/41e3b09cd2e18a6e099e16e5329e9fcd5d33ff88/research/gilbreath_dyadic_coexisting_gate_interactions_erase_integral_defect_20261214.md), the [single-board restriction](https://github.com/eliottcassidy2000/abstract-structures/blob/18f22a542a44cd7dece6b7b05cbe94cff9b85da6/cards/marked-ray-escape/gilbreath-integral-wall-one-board-rigidity.md), the [59-step Collatz 27 block](https://github.com/eliottcassidy2000/math/blob/2a4b11b61dba05c06cafcca571c9f536b30a6555/05-knowledge/results/session53_g27_collatz_cooper_20261024/collatz27-repeated-block/REPORT.md), and the [source-preserving 127 exits](https://github.com/eliottcassidy2000/math/blob/869fa612aa9e6e647e74b4078666081f40daea67/05-knowledge/results/collatz_paid_exit_127_20261012.md). Our finite parity-word convention is the shortcut map in [Bernstein–Lagarias](https://websites.umich.edu/~lagarias/doc/bernstein.pdf).

## Correction: endpoint weights run from the latest odd step backwards

The [first common-endpoint note](https://github.com/eliottcassidy2000/math/blob/bc4488bca5dcd14490db86ef8b665c02e91dfc65/research/collatz_27_127_common_endpoint_gate_cube_rule90_20261214.md) mistakenly ordered the weights by earlier odd bits. For T_ε(x)=x/2 if even and (3x+ε)/2 if odd, ε=±1, and odd sites u_1<…<u_a, the forward identity is
```
2^N T_ε^N(x) = 3^a x + ε Σ_(i=1)^a 3^(a−i) 2^u_i.
```
The two-odd word gives (9x+5ε)/4, not (9x+7ε)/4. The written recurrence that counted earlier odd bits did not check actual forward words. Inverse integrality follows from the correct endpoint congruence: if the last site is odd, the identity gives 2y≡ε mod 3 and the inverse (2y−ε)/3, then the prefix congruence follows by dividing by 3. If the last site is even, replace y by 2y. Induct; sufficiently large endpoints preserve positivity.

The local cube certificate becomes correct by listing optional sites **latest first**, j_1>…>j_r, and counting fixed odd bits in that same order. Let c be the number of fixed odd sites, F_i the number strictly later in time than j_i, x_i=2^j_i, P_i the weighted fixed-odd sum between j_i and j_(i+1), f_i its number of terms. In P_i each 2^u is weighted by 3^(number of later sites of that interval). Let P_tail be the corresponding fixed-odd sum at sites earlier than j_r. The exact tests are
```
x_r+2P_tail ≡ 0 mod 3^(c−F_r),
x_i+2P_i−3^f_i x_(i+1) ≡ 0 mod 3^(c−F_i+r−i),  i<r.
```
Necessity compares all-on with the earliest optional removed and compares the two omissions at successive optional sites; the common factor from later odd sites is 3^(F_i+i−1). For sufficiency fix the number k of active optional sites. Exchanging adjacent optional sites in latest-first order changes the weighted constant by the tested quantity times 3^(F_i+A), where A counts the active optional sites preceding that pair in this order. Since k−A≤r−i, this preserves the congruence modulo 3^(c+k). Thus each weight k can be tested on the first k optionals in latest-first order. For bridging weights set Z_i=x_i+2 times the weighted sum of fixed sites chronologically earlier than j_i. Then Z_i−3^f_i Z_(i+1) is the tested difference, so backwards induction from the first test gives Z_i≡0 mod 3^(c−F_i). Turning on the next optional changes the constant by 3^(F_i+i−1) Z_i and preserves the old precision. The factor ε is a unit in every congruence and does not affect admissibility.

With no fixed odd sites the chronological minimum r-cube has positions **0,2,8,26,80,…**, not the reversed spacing published previously. Indeed in chronological order the successive gaps must be divisible by 2,6,18,…, since 2 has order 2·3^(a−1) modulo 3^a. The same minimum total span 3^(r−1)−1 survives: 4 free bits in 27 slots and 5 in 127 slots. As a literal three-way witness, marking (0,2,8) and taking endpoint 20 after 9 steps gives starts
```
10240,3413,3412,1137,3328,1109,1108,369
```
in binary mask order. Their third mixed difference is −3072 and has exact valuation 10 (=8+3−1), whereas the originally written shape (0,6,8) admits no common endpoint. The previous actual plus-orbit squares were already correct and are independently replayed here.

## All one-bit moves, including additions, on 27 and 127 for both signs

Let y be the state immediately after site j and A the number of earlier odd steps in the actual prefix. Changing the bit from even to odd changes the prefix input by −2^j(4y+ε)/3^(A+1); the opposite flip negates it. Therefore the single site is switchable at the same endpoint iff this source is integral and positive; the 3-adic test is exactly 3^(A+1) dividing 4y+ε. In the four seed histories below all qualifying switches are deletions; there are **no** individual additions. A full optional cube must include every single flip at the baseline, so ruling out additions also rules them out as freely optional directions. This does **not** rule out a different same-endpoint word with several changes but no corresponding single-site switch.

| Seed, sign | optional sites | starts in mask order | common state immediately after second site | integer mixed difference |
|---|---:|---|---:|---:|
| 27, + | 0,3 | 27, 82, 83, 250 | 47 | 112 |
| 27, − | 0,4 | 27, 80, 75, 224 | 7 | 96 |
| 127, + | 0,8 | 127, 382, 383, 1150 | 1640 | 512 |
| 127, − | 0,2 | 127, 380, 379, 1136 | 142 | 504 |

Once the actual history reaches a repeated cycle, every later revisit of the same site-phase increases A by the cycle's number of odd steps; checking one full repeat with no site switches excludes all subsequent switches. This matters for 27 under the minus variant: its second switch occurs inside the first visit to its eventual cycle. The mixed-difference valuations are 4,5,9,3 respectively, exactly j+1. In general for r optional sites, latest j, and a unmarked odd sites earlier than j, the on-minus-off difference is (−1)^r 2^(j+r−1)(4y+ε)/3^(a+r), by multiplying each preceding inverse-factor difference (1/3−1). Since 4y+ε is odd, its valuation is exactly j+r−1. This is a real third-order carry in the 9-step example, not a 3-modular rank statement about Gilbreath.

## Overlap is measurable, and it does not force integer interaction

For parity the forward cone is (1+S)^h, the sheared Rule 90 filter, with active support S_h={j : j is a binary submask of h}. Two cones displaced by t share C_h(t)=|S_h∩(t+S_h)| input addresses. This is not physical overlap of the enclosing triangles: the signed-displacement generating function is exactly ∏_(b bit of h)(2+z^(2^b)+z^(−2^b)). Depth 27 selects the four blocks 8q+{0,1,2,3}, q=0,1,2,3. Depth 127 selects every address 0,…,127. Overlaying cones launched at the two optional sites gives:

| Seed, sign | displacement | shared taps at depth 27 | shared taps at depth 127 | later gate seen by the first cone at depth 27? |
|---|---:|---:|---:|---|
| 27, + | 3 | 4 | 125 | yes |
| 27, − | 4 | **0** | 124 | no |
| 127, + | 8 | 12 | 120 | yes |
| 127, − | 2 | 8 | 126 | yes |

The later cone sees its own gate at the unique endpoint but not the earlier gate; the two-bit readout on the two toggles is therefore invertible in every case, regardless of overlap. In the minus-27 square the two depth-27 filters have **disjoint active taps**, yet the integer mixed response is 96. That is an exact counterexample to inferring independent integer responses from disjoint Rule 90 supports.

For the actual Gilbreath half-gap input, let a_i=(p_i−1)/2 mod 2 for consecutive odd primes. Half-gap parity is (1+S)a, so depth 127 is (1+S)^128 a=a_i+a_(i+128). This is endpoint information about prime residues, not a Collatz update or a height bound. Independently replaying Kaczynski's marked layer bank gives mod-3 ranks **78,113,127** at interaction orders 1,2,3. Its particular first-order marked index is 125=5³, not a mod-3 defect at that coordinate. The full lattice and the restriction that individual extreme coefficients be ±1 are compatible. On the Collatz side, the analogous distinction is between independent parity-address reads and a common actual integer endpoint. Neither transfers a bound on actual signs, primes, or Collatz descent.

### Exact replay

9,330 fixed/optional banks through 8 sites, for both signs, tested against reverse integer trajectories and verified forward at every compatible corner (55,976 successful corner replays); four full seed squares, the small 3-cube, and the mod-3 bank ranks.

```js
const mod=(x,m)=>(x%m+m)%m;
const T=(x,e)=> (x&1n)?(3n*x+e)/2n:x/2n;
function trace(x,n,e){const w=[],v=[x];for(let i=0;i<n;i++){w.push(Number(x&1n));x=T(x,e);v.push(x);}return {w,v};}
function back(y,w,e){for(let i=w.length-1;i>=0;i--){if(!w[i])y*=2n;else{y=2n*y-e;if(y%3n)return null;y/=3n;}}return y>0n?y:null;}
function C(w){let x=0n;for(let i=0;i<w.length;i++)if(w[i])x=3n*x+(1n<<BigInt(i));return x;}
function crit(t){
 const J=t.flatMap((v,i)=>v===2?[i]:[]).reverse(),r=J.length;
 const fixed=t.flatMap((v,i)=>v===1?[i]:[]).reverse(),c=fixed.length;
 const X=J.map(i=>1n<<BigInt(i)),F=J.map(i=>fixed.filter(u=>u>i).length);
 function sum(a){return a.reduce((z,u,i)=>z+(1n<<BigInt(u))*3n**BigInt(i),0n);}
 const tail=fixed.filter(u=>u<J.at(-1));
 if((X.at(-1)+2n*sum(tail))%3n**BigInt(c-F.at(-1)))return false;
 for(let i=0;i+1<r;i++){
  const p=fixed.filter(u=>J[i+1]<u&&u<J[i]);
  if((X[i]+2n*sum(p)-3n**BigInt(p.length)*X[i+1])%3n**BigInt(c-F[i]+r-i-1))return false;
 }
 return true;
}
let banks=0,wordChecks=0;
for(let n=1;n<=8;n++)for(let k=0;k<3**n;k++){
 const t=Array.from({length:n},(_,i)=>Math.floor(k/3**i)%3);if(!t.includes(2))continue;
 const J=t.flatMap((v,i)=>v===2?[i]:[]),all=t.map(v=>Number(v!==0)),p=3n**BigInt(all.reduce((a,b)=>a+b,0)),two=1n<<BigInt(n);
 const B=C(all);let z=0n;
 while((two*z-B)%p)z++;
 for(const e of [1n,-1n]){
  const y=mod(e*z,p)+p*100n;
  let valid=true;
  for(let m=0;m<2**J.length;m++){
   const w=t.map((v,i)=>v===2?m>>J.indexOf(i)&1:v),x=back(y,w,e);
   if(x===null){valid=false;continue;}
   const u=trace(x,n,e);if(u.v[n]!==y||u.w.join()!==w.join())throw Error("back-forward");
   wordChecks++;
  }
  if(valid!==crit(t))throw Error(["certificate",t,e.toString()]);
 }
 banks++;
}
const data=[
 [27n,1n,3,[27n,82n,83n,250n],112n,4,125],
 [27n,-1n,4,[27n,80n,75n,224n],96n,0,124],
 [127n,1n,8,[127n,382n,383n,1150n],512n,12,120],
 [127n,-1n,2,[127n,380n,379n,1136n],504n,8,126]
];
const D=d=>Array.from({length:d+1},(_,j)=>j).filter(j=>(j&d)===j);
for(const [s,e,j,bank,delta,o27,o127] of data){
 const {w,v}=trace(s,136,e),sites=[];let A=0,first=null,seen=new Map();
 for(let i=0;i<136;i++){
  if(first===null&&seen.has(v[i]))first=[seen.get(v[i]),i];
  seen.set(v[i],i);
  if((4n*v[i+1]+e)%3n**BigInt(A+1)===0n)sites.push(i);
  A+=w[i];
 }
 if(sites.join()!==[0,j].join()||!first)throw Error("flips");
 for(let i=first[1];i<first[1]+first[1]-first[0];i++)if(sites.includes(i))throw Error("cycle flip after one period");
 if(bank[3]-bank[2]-bank[1]+bank[0]!==delta)throw Error("difference");
 for(let m=0;m<4;m++){
  const {w:b,v:u}=trace(bank[m],136,e);
  if(u[j+1]!==v[j+1]||b.some((x,i)=>x!==(w[i]^(i===0?(m&1):i===j?(m>>1&1):0))))throw Error("square");
  for(const [d,ol] of [[27,o27],[127,o127]]){
   const S=D(d);if(S.filter(x=>S.includes(x-j)).length!==ol)throw Error("overlap");
   const r=(seq,k)=>S.reduce((z,x)=>z^seq[x+k],0);
   if((r(b,0)^r(w,0))!==((m&1)^(S.includes(j)?m>>1&1:0))||(r(b,j)^r(w,j))!==(m>>1&1))throw Error("read");
  }
 }
}
const third=[10240n,3413n,3412n,1137n,3328n,1109n,1108n,369n];
let sum=0n;
for(let m=0;m<8;m++){
 const {w,v}=trace(third[m],9,1n),J=w.flatMap((b,i)=>b?[i]:[]);
 if(v[9]!==20n||J.join()!==[0,2,8].filter((_,j)=>m>>j&1).join())throw Error("cube");
 sum+=(m===1||m===2||m===4||m===7?1n:-1n)*third[m];
}
if(sum!==-3072n)throw Error("cubic");
function interactionRanks(N,p,T){
 const bin=[[1]];for(let a=1;a<=N;a++)bin.push(Array.from({length:a+1},(_,j)=>((bin[a-1][j]||0)+(bin[a-1][j-1]||0))%p));
 const L=[];for(let b=1;b<=N;b*=2)L.unshift(N-b);
 let prev,ranks=[];
 for(let t=1;t<=T;t++){
  const now=L.map((a,l)=>bin[a].map((v,j)=>v>0||t>1&&L.slice(0,l).some((c,h)=>prev[h].some((yes,i)=>yes&&(bin[a-c][j-i]||0)>0))));
  const piv=[],rows=[];
  for(let l=0;l<L.length;l++)for(let j=0;j<=L[l];j++)if(now[l][j]){
   const u=Array(N+1).fill(0);for(let z=0;z<=N-L[l];z++)u[j+z]=bin[N-L[l]][z];
   for(let i=0;i<=N;i++)if(u[i]){
    if(!piv[i]){let inv=1;while(inv*u[i]%p!==1)inv++;piv[i]=u.map(x=>x*inv%p);rows.push(i);break;}
    const x=u[i];for(let z=i;z<=N;z++)u[z]=(u[z]+p*p-x*piv[i][z])%p;
   }
  }
  ranks.push(rows.length);prev=now;
 }return ranks;
}
const rank=interactionRanks(127,3,3);
if(rank.join()!=="78,113,127")throw Error("rank");
console.log({banks,wordChecks,rank});
```
