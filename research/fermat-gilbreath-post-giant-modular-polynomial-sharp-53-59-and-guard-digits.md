# Post-giant Gilbreath polynomial codes: exact modular repair on the 24-site bank

Dec 18, 2026. [Hardy's signed boundary polynomial](https://github.com/eliottcassidy2000/math/blob/e57fad65e3d679e16c07206d19226d747652f863/research/hardy-gilbreath-depth118-post-giant-invertible-polynomial-code.md) recovers h integer drivers from h reads, and h+4 exact integer reads tolerate one wrong report and two erasures. [Erdős's terminal aperture](https://github.com/eliottcassidy2000/math/blob/d7b5c9f5cba0d1ab0e8177150355dab9c02aca51/research/erdos-gilbreath-irregular-short-append-terminal-aperture-and-prime-wheel.md) tests the real integer budget rather than parity. The question here: can the enormous signed reads be replaced by small residue packets without losing that fault guarantee?

## 1. Exact finite answer, not just a sufficient large modulus

Use the original synthetic depth-118 tape and the exact 24-site irregular append bank, with h distinct marks, all at offsets ≤144:

    6,14,20,26,30,32,36,54,56,60,72,74,86,90,92,96,102,104,110,114,116,132,134,144.

Every four- or six-site subset is congruentially admissible with the old tape: for each prime at most old length +6, either more than six residues are missing or some missing residue is absent from the entire available site set. This is checked directly below and is NOT proof of a consecutive-prime realization. Let c be the actual integer left boundary of the new gap-only triangle. In Hardy's certified sign interval write

    E(j)=[z^(h−1)] (Σ c_i z^i)/((1−z)(1+z)^j),  j=0,…,h+3.

The E(j) are baseline-subtracted reads, not raw height reductions at the terminal wall. The exact minima are:

| marks h | placements | distinct c | largest c_i | least clean common modulus | least common modulus correcting 1 lie + 2 erasures | read count |
|---:|---:|---:|---:|---:|---:|---:|
|4|10626|8490|60|55|59|8|
|6|134596|80911|55|53|53|10|

For both banks the code at the optimum modulus has *exactly* distance five. In particular the single common prime 59 corrects the specified faults on either known-length bank. All packets fit in six bits; the old baseline and length must be known. Faults are charged per named report, not per modulus group, as in the original model. If the entire shared prime channel is faulty, this theorem does not apply.

Proof of minimality: for every m=2,…,52 in the six-mark case there is a pair of distinct boundary vectors coordinatewise congruent mod m, hence every read agrees. Example at m=52: offsets (6,14,20,26,30,32) and (6,14,20,26,30,144), boundary c=(3,1,0,1,1,0) versus (3,1,0,1,1,52). At m=53 all 80,911 vectors are distinct modulo 53. Hardy's integer-valued polynomial basis change has determinant ±1; because 53 is prime and all ten addresses are distinct modulo 53, any six reports distinguish every distinct vector. Sharp distance-five witness is the pair of offsets (6,14,26,74,116,144), (14,54,86,114,116,144); the ten residue words are (38,20,12,3,27,1,40,30,49,46) and (38,20,12,3,27,50,16,52,37,19).

For h=4 every m≤54 and m=56,57 gives a full residue collision. Moduli 55,58 distinguish the complete vectors but have distance two. For m=55 the pair c=(7,1,26,21) and (18,12,15,10) agrees on j=0,1,2,5 and in fact differs at just two of eight coordinates. For m=58 take (16,13,13,12) versus (45,42,42,41); these agree on j=0,1,2,4 and again differ at just two. Thus even one lie prevents correction below 59. At 59 all vectors are distinct modulo 59 and all four-address submatrices are nonsingular. Exact distance-five witness is (6,30,92,116), (14,54,56,96), giving residue words (32,19,12,8,4,56,43,21) and (32,19,12,4,47,16,22,58).

This repairs the named integer *driver boundary* over the synthetic bank, not every original gap, a positive placement solution, or the terminal prime-2 wall.

## 2. General modular sampling: the weighted Pascal minimum-distance recursion

Write C_p(P,h) for evaluations of Σ_(i<h) a_i binom(j,i) on j mod P, where P is a power of p≥h. Aggregate sample multiplicity into weights w_j; zero weights represent locations omitted. A nonzero coefficient vector's distance from zero is the sum of weights where its evaluation does not vanish. The least such weight is exact even with arbitrary nonnegative weights. Since Hardy's basis change is integral unimodular, this applies to all h drivers, not just the finite bank.

For P=pm, h=am+r, 0≤r<m, arrange each low address i into p high-digit rows. Sort those p weights; S_i(k) is the sum of its k lightest weights. Lucas gives arbitrary low-address coefficient functions at high degrees 0,…,a−1 and a degree-a coefficient in C_p(m,r). Thus

    D(P,h,w) = min( min_i S_i(p−a+1) if a>0,
                    D(m,r,(S_i(p−a))_i) if r>0 ).

If h=P the answer is min_i w_i; if h=0 use infinity. Proof: when the top coefficient vanishes identically, a nonzero degree≤a−1 high-digit polynomial on some low address has at least p−a+1 nonzeros, attained by choosing roots at all but the lightest high-digit slots. When it is not zero, at every low address in its support the high-degree-a polynomial has ≥p−a nonzero evaluations; its other coefficients are free and can realize exactly those lightest slots with the prescribed leading coefficient. Recurse on the top coefficient's low-address support. This is a weighted minimum-distance result, complementing the earlier [weighted nearest-codeword decoder](https://github.com/eliottcassidy2000/math/blob/64c5121701b52c34cfcca434d15c3be54548e8f2/research/fermat-gilbreath-moving-tail-erasure-decoder-and-336-cut-through-thirty-million.md). It takes O_p(P) operations. Checked exhaustively on 375 weighted small-code fixtures.

Crucially reading all samples modulo p^s cannot improve the full coefficient code's minimum distance over reading modulo p. Scale a minimizing F_p vector by p^(s−1) to get equality; every nonzero difference mod p^s can first divide its common p-power and reduce its primitive part mod p for the lower bound. For a composite fixed modulus the minimum distance is the minimum over its prime factors, by CRT. Extra precision WITHOUT an explicit guard-digit budget is not a cure for lost redundancy.

For arbitrary integral driver boundaries, with ten reads and h6, p2,3,5,7 all have distance2, not5. For distance5 using the same precision as the target, the least consecutive read counts are 22,24,25,20 respectively (outside Hardy's ten-read certified short interval). Primes≥11 give distance5 in ten.

## 3. Exact guard digits for arbitrary integer vectors, same short sample bank

There is another fix: recover c mod p^s while reading E(j) modulo p^(s+g), allowing extra digits in the reports. If n=h+b and b=2t+e, a difference must be detected on at least b+1 reports. For every h-subset J of sample addresses, the evaluation matrix must therefore determine c mod p^s from the higher-precision readings. The sharp extra exponent g is the maximum p-loss of any entry in its inverse, over all J.

Evaluate the polynomial at 0,…,h−1 to get a unimodular substitute for the coefficient vector. Lagrange interpolation uses

    L_{J,j}(z) = ∏_(k∈J\{j})(z−k)/(j−k).

At any missing target z∈[0,h−1], the valuation loss in the coefficient for the j-th report is

    Σ_(k∈J\{j}) [v_p(j−k)−v_p(z−k)].

For each j,z distinct, sort the scores over all other allowed k, and take the largest h−1. Maximizing over z and j (and zero) gives the exact uniform guard without enumerating all h-subsets. If each read j has its own precision, first maximize over z only: the resulting g_j is the coordinatewise optimal guard budget. Sufficiency follows by interpolation on any h uncorrupted positions. Necessity: choose the h-subset and Lagrange column with maximal loss; change only the j-th value there by p^(s+g_j−1). All coefficients of the reconstructed polynomial are p-integral, and a target coefficient differs at precision s. Clear prime-to-p denominators by one p-unit to get an actual integer-valued polynomial, not merely a rational artifact. All other selected values are zero. Up to b outside reports may differ; splitting those between the two admissible fault patterns gives the violating transcript. For g_j=0 the claim is trivial. This applies to any s≥1 and arbitrary integer-valued polynomials.

| h | n | p | no-guard distance | sharp uniform extra digits | total individually optimized guard digits |
|---:|---:|---:|---:|---:|---:|
|6|10|2|2|6|50|
|6|10|3|2|4|26|
|6|10|5|2|1|10|
|6|10|7|2|1|6|
|6|10|11|5|0|0|
|24|28|2|1|10|264|
|24|28|3|2|8|156|
|24|28|5|2|5|108|
|24|28|7|2|3|84|
|24|28|11|1|2|46|
|24|28|13|2|2|34|
|24|28|17|1|1|22|
|24|28|19|1|1|18|
|24|28|23|1|1|10|
|24|28|29|5|0|0|

For six drivers at p=2, the individually optimal profile is (6,6,4,4,5,5,4,4,6,6), saving 10 guard bits relative to uniform 6 per report. At p=3 it is (4,2,2,3,2,2,3,2,2,4), saving 14 ternary digits. These are full-lattice claims, not lower bounds on the finite positive driver bank. The latter is why the actual 53/59 prime readers can be cheaper.

## 4. Replay: finite banks and exact distances

```js
const sites=[6,14,20,26,30,32,36,54,56,60,72,74,86,90,92,96,102,104,110,114,116,132,134,144];
const w="010000010000111101010010100110101011011010110110110101011010001001110011010110010000010011010101001101110110010000010", F=[108,107,89,88,68,67,51,49,48,47,44,43,41,2];
let H=(1n<<118n)+1n,E=0n,x=0n,old=[2n*H,x];
for(let i=0;i<w.length;i++){let p=117-i,z=1n<<BigInt(p);H+=BigInt(w[i]==="1"?1:-1)*(z+E);x-=2n*H;old.push(x);if(F.includes(p))E+=z;}old.reverse();
const prime=p=>p>=2&&Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(q=>p%q);
for(let p=2;p<=old.length+6;p++)if(prime(p)){
 const P=BigInt(p),res=new Set(old.map(v=>Number((v%P+P)%P))),missing=Array.from({length:p},(_,i)=>i).filter(i=>!res.has(i));
 if(missing.length===0)throw Error("base");
 const plus=new Set(sites.map(i=>Number(((old.at(-1)+BigInt(i))%P+P)%P)));
 if(missing.length<=6&&missing.every(v=>plus.has(v)))throw Error("not globally admissible");
}
function bin(n,k){if(!k)return 1;if(n<k)return 0;let a=1;for(let i=1;i<=k;i++)a=a*(n-i+1)/i;return a;}
function comb(n,h,f){function go(i,B){if(B.length===h){f(B);return;}for(let j=i;j<=n-(h-B.length);j++)go(j+1,[...B,j]);}go(0,[]);}
function scan(h){
 const map=new Map,n=h+4;
 comb(sites.length,h,B=>{let marks=B.map(j=>sites[j]),r=marks.map((v,i)=>(v-(marks[i-1]??0))/2),c=[];
  while(r.length){c.push(r[0]);r=r.slice(1).map((v,j)=>Math.abs(v-r[j]));}
  if(!map.has(c.join(",")))map.set(c.join(","),{c,marks});
 });
 const data=[...map.values()], A=Array.from({length:n},(_,j)=>Array.from({length:h},(_,i)=>Array.from({length:h-i},(_,l)=>(-1)**l*bin(j+l-1,l)).reduce((a,b)=>a+b,0)));
 const vals=data.map(({c})=>A.map(row=>row.reduce((s,a,i)=>s+a*c[i],0))),subs=[];
 comb(n,h,B=>subs.push(B));
 let firstClean=null,firstRobust=null,witnesses=[];
 for(let m=2;m<=61;m++){
  const v=vals.map(row=>row.map(z=>(z%m+m)%m));let bad=null;
  // first h consecutive rows are unimodular; if they collide, all rows collide.
  const list=prime(m)&&m>=n?[subs[0]]:subs;
  for(let B of list){let seen=new Map;for(let i=0;i<v.length;i++){
   let key=0;for(let j of B)key=key*m+v[i][j];
   if(seen.has(key)){let other=seen.get(key);bad={m,B,other:data[other],current:data[i],dist:v[i].reduce((s,x,j)=>s+(x!==v[other][j]),0)};break;}seen.set(key,i);
  }if(bad)break;}
  if(firstClean===null&&(!bad||bad.dist>0))firstClean=m;
  if(!bad){firstRobust=m;break;}witnesses.push(bad);
 }
 return {distinct:data.length,firstClean,firstRobust,witnesses};
}
const a=scan(4), b=scan(6);
if([a.distinct,a.firstClean,a.firstRobust,b.distinct,b.firstClean,b.firstRobust].join()!=="8490,55,59,80911,53,53")throw Error("finite bank");
```

## General recursion replay
```js
function D(p,P,h,w){
 if(!h)return Infinity;if(P===1)return w[0];let m=P/p,a=Math.floor(h/m),r=h%m;
 if(a===p)return Math.min(...w);
 let low=Infinity,top=[];
 for(let i=0;i<m;i++){
  let z=Array.from({length:p},(_,b)=>w[b*m+i]).sort((a,b)=>a-b);
  let sum=k=>z.slice(0,k).reduce((a,b)=>a+b,0);
  if(a)low=Math.min(low,sum(p-a+1));top[i]=sum(p-a);
 }
 return Math.min(low,r?D(p,m,r,top):Infinity);
}
function distance(p,h,n){
 let P=1;while(P<h)P*=p;let w=Array(P).fill(0);for(let j=0;j<n;j++)w[j%P]++;
 return D(p,P,h,w);
}
function vp(x,p){x=Math.abs(x);let a=0;while(x&&x%p===0){x/=p;a++;}return a;}
function guards(p,h,n){
 let out=Array(n).fill(0);
 for(let z=0;z<h;z++)for(let j=0;j<n;j++)if(z!==j){
  let s=[];for(let k=0;k<n;k++)if(k!==z&&k!==j)s.push(vp(j-k,p)-vp(z-k,p));
  s.sort((a,b)=>b-a);out[j]=Math.max(out[j],s.slice(0,h-1).reduce((a,b)=>a+b,0));
 }
 return out;
}
if(guards(2,6,10).join()!=="6,6,4,4,5,5,4,4,6,6")throw Error("guard");
if(guards(3,6,10).join()!=="4,2,2,3,2,2,3,2,2,4")throw Error("guard");
for(let p of [2,3,5,7])if(distance(p,6,10)!==2)throw Error("distance");
if(distance(11,6,10)!==5)throw Error("distance");
```

## 5. Three fresh historical anchors

- [March's relative-permutation moment computation](https://github.com/eliottcassidy2000/math/commit/dad92633c6bc1be6e2501a5c9802a6ad3dbc7ea0): exactly 53 compatible relative permutations at order five; the census reduces a double product to one named difference. Here 53 is independently the least robust modulus for the six-mark integer boundary.
- [March cyclic tournament pairing](https://github.com/eliottcassidy2000/math/commit/24a89e243443a360ad3c549dddf127c48e64cc15): one cyclic H=175 class has 59 odd cycles and 14 disjoint pairs; the competing Paley class has more single cycles and fewer pairs. Here 59 is the sharp four-mark modulus, not a cycle census.
- [June Reed–Muller tiling-cube ladder](https://github.com/eliottcassidy2000/math/commit/3c3a18ed2781b76446a3ef83ba88103252eec476): the blue-tiling code is dual-containing and its self-dual defect equals the hypotenuse tile count; the H mod4 degree bound induces vanishing XORs on sufficiently large affine flats. The new weighted read-distance recursion uses the ordered Pascal coefficient window rather than a total-degree Boolean code.

Next: retain actual driver height and congruential legality together; the modular read is only a lossless retrieval of a bounded synthetic boundary, not the arithmetic mechanism forcing it to cool at the prime-2 wall.
