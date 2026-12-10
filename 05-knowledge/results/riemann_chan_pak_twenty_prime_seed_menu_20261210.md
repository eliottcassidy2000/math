# The same two strong graft seeds cover twenty prime clocks

Keep the exact S225 graft and the [two seeds that repaired the six-clock hole](gauss_chan_pak_two_seed_six_clock_full_lifts_20261210.md). The following **twenty primes** can now be prescribed simultaneously at arbitrary prime-power precision, with an odd target at 2:

    2, 3, 5, 7, 11, 19, 29, 31, 53,
    653, 691, 1283, 1579, 1811, 2459, 2467, 3253, 3467, 3547, 3803.

This is still a residue-coverage theorem, not realization of every odd integer as a Hamilton count. For each target one of the same two strong seeds works on a full progression of sufficiently large graft depths. The two seeds have root 0 and literal outgoing masks [6,12,8,1] and [20,9,26,17,2], with states (5,1,7,1) and (13,2,18,3) in the [S225 convention](session225_graft_recovery_20261108/PROOF.md).

## Nine small clocks: keep the shared address

In the old base cyclic interface j mod 21840, append new clocks with these order/interface pairs:

| p | matrix period | gcd with the lcm of the old six periods |
|---|---:|---:|
| 11 | 3660 | 60 |
| 19 | 762 | 6 |
| 31 | 29790 | 30 |

The pairwise gcds among these three periods all divide 21840, so they need no enlargement of the shared address. Use only regular phases, i.e. ones with a unit first lift derivative. The second seed has every 11- and 19-residue in **each** of its shared classes. The first seed is not universal by class at either: at 11 it misses one value in 20 of its 60 classes, and at 19 it has 17 of 19 residues in all six classes. Thus the joint coverage does need a two-seed calculation; it would be incorrect to append both primes independently to the first seed.

For each of the 209 requested pairs of base residues at 11 and 19, filter first-seed interface addresses by the two new masks, then union their six-clock coverage with the second seed's six-clock coverage. All 7,746,480 base targets pass for every requested pair. Both seeds have every mod-31 value regular in every shared class, so 31 appends independently. In total there are 50,189,443,920 base tuples for the nine clocks, checked by a compressed calculation rather than by constructing a Boolean array that large. The base output precisions are 32, 9, and the first powers of all other odd primes. The original dyadic lift and the odd-prime unit-derivative lift apply unchanged, provided the period exponents are preserved as below.

A useful negative check: trying 17 alone on the older six clocks with this same pair misses 36 **regular** base tuples. One has (mod 32,9,7,5,53,29,17) values (7,2,5,4,12,28,0). This is not a claimed intrinsic 17-adic obstruction; it only identifies a failed regular-phase filter, and the clock 17 additionally has incompatible old prime exponents in its base period.

The new mod-11 clock is a modular read of the graft's integer recurrence. It is not a crystalline chart at the prime of bad reduction for the level-11 elliptic curve, and it supplies no comparison of that curve's Hodge line with the graft.

## Eleven large clocks: count regular coset points

Use the [quartic coset attachment argument](https://github.com/eliottcassidy2000/math/commit/724107017dde75e1814b0a2d2629bde34852393c) on the augmented bank. If a new prime p has matrix order P>p³ (p≥5), the reduction has irreducible degree four. Indeed a 3+1 split has order dividing p³−1, a split with largest block degree two has order at most p(p²−1), and an all-linear split at most p(p−1); these bounds allow repeated factors and their unipotent contribution. Thus the orbit may be read in F_(p^4)^×. For any nonzero seed and any old time address modulo the current period lcm L, the accessible orbit is a coset of size P/D, where D=gcd(P,L).

The output and the first lift derivative are the linear functionals e_1 and e_1(K^P−I)/p modulo p. Repeated squaring modulo p² checks that they are independent. For a coset of a multiplicative subgroup in F_(p^4)^×, any nontrivial additive Fourier sum is bounded by p², by expansion in multiplicative characters and the Gauss-sum norm (the latter follows by multiplying by the conjugate and using additive orthogonality). Counting a prescribed output, then subtracting those points whose independent derivative vanishes, shows that the number of regular phases is at least

    (P/D)(1/p−1/p²) − 2p².

The following attachment order gives a strictly positive bound throughout:

| p | P | D |
|---:|---:|---:|
| 653 | 181824635280 | 240 |
| 691 | 37998017560 | 40 |
| 1283 | 677402248980 | 60 |
| 1579 | 1036041780680 | 40 |
| 1811 | 537828491892 | 12 |
| 2459 | 6093725185960 | 40 |
| 2467 | 6173413219320 | 120 |
| 3253 | 37326304825360 | 80 |
| 3467 | 72241269783960 | 120 |
| 3547 | 26381136650280 | 120 |
| 3803 | 20917284417048 | 24 |

At each step the new prime is absent from all preceding base periods. Moreover the new P never has more p_i-adic valuation at any preceding clock prime p_i than that clock's own period. Thus increasing the lift precision on any selected p_i changes no pairwise CRT gcd, and the existing time address remains valid. The construction is a joint certificate, not a union of individually plausible clocks. For example importing 509 verbatim from a six-clock extension would raise its address divisor to 30,480 and fail this easy coset inequality after adding 19; 1787 also interferes with the earlier 19-adic lift. They are not included here.

As in the [first-arrival calculation](slack_seminar_chan_pak_graft_first_arrival_law_20261210.md), this says nothing economical about the smallest realizing depth. It is also separate from the Chan–Pak absolute-count question discussed in [their paper on counting coincidences](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf). The coverage proof exploits two genuinely different witnesses and a shared CRT interface, rather than gluing independently selected prime values.

## Replays

First, the finite small-clock cover (plain Node; the first four columns of the CRT table use only regular phases). This checks the base presentation for both seed states. The rooted-tournament census and the higher-digit lift are as in the linked six-clock proof.

```js
const K=[[5,-5,27,-22],[1,-1,6,-6],[5,-4,29,-20],[1,-1,7,-6]],L=21840,mods=[32,9,7,5,53,29,11,19,31,17],p=[2,3,7,5,53,29,11,19,31,17],P=[16,78,42,40,148876,707280,3660,762,29790,41760],seeds=[[5,1,7,1],[13,2,18,3]],g=(a,b)=>b?g(b,a%b):a;
const md=(v,m)=>(v%m+m)%m;
function step(v,m){const [a,b,c,d]=v;return [md(5*a-5*b+27*c-22*d,m),md(a-b+6*c-6*d,m),md(5*a-4*b+29*c-20*d,m),md(a-b+7*c-6*d,m)];}
function pow(n,m){let X=Array.from({length:4},(_,i)=>Array.from({length:4},(_,j)=>+(i===j))),A=K;const mul=(A,B)=>A.map(r=>r.map((_,j)=>md(r.reduce((s,x,i)=>s+x*B[i][j],0),m)));for(;n;n=Math.floor(n/2),A=mul(A,A))if(n%2)X=mul(X,A);return X;}
function build(seed,i){let b=mods[i],m=b*p[i],D=g(P[i],L),lo=new Uint32Array(D),hi=new Uint32Array(D),r=pow(P[i],m)[0],v=seed.slice();
 for(let j=0;j<32;j++)v=step(v,m);
 const init=v.map(x=>x%b);
 for(let j=32;j<32+P[i];j++){let a=v[0]%b,delta=md(r.reduce((s,x,k)=>s+x*v[k],0)-v[0],m);if(delta%b)throw Error("phase "+i);if(delta){if(a<32)lo[j%D]|=1<<a;else hi[j%D]|=1<<(a-32);}v=step(v,m);}
 if(v.map(x=>x%b).join()!==init.join())throw Error("period "+i);return {D,lo,hi};
}
const bank=seeds.map(s=>mods.map((_,i)=>build(s,i)));
const vals=(mask)=>{let a=[];while(mask){let t=mask&-mask;a.push(31-Math.clz32(t));mask^=t;}return a;};
const base=bank.map(B=>{const out=[];for(let j=0;j<L;j++){
 let A=B.slice(0,4).map(x=>vals(x.lo[j%x.D])), e=B[4], f=B[5], ee=vals(e.lo[j%e.D]).concat(vals(e.hi[j%e.D]).map(z=>z+32)), ff=f.lo[j%f.D],z=[];
 if(ff)for(let a of A[0])for(let b of A[1])for(let c of A[2])for(let d of A[3]){if(a%2!==1)throw Error('parity');let idx=((((a>>1)*9+b)*7+c)*5+d)*53;for(const x of ee)z.push(idx+x);}
 out.push([z,ff]);}
 return out;});
const N=267120, all=(1<<29)-1, cntp=x=>vals(x).length;
function count(A){let z=0;for(let i=0;i<N;i++)if(A[i]!==all)z+=29-cntp(A[i]);return z;}
function tab(s, filt){let C=new Uint32Array(N), B=bank[s],Q=base[s];
 for(let j=0;j<L;j++)if(filt.every(([i,a])=>B[i].lo[j%B[i].D]>>a&1)){const [l,r]=Q[j];for(let t of l)C[t]|=r;}
 return C;}
const base0=tab(0,[]),base1=tab(1,[]);
console.log({entries:base.map(b=>b.reduce((s,[a])=>s+a.length,0)),base0:count(base0),base1:count(base1)});
function test(ix){let bad=0,worst=0,witness=null;let mx=0;
 let trials=0;
 const f=(filt=[],j=0)=>{
  if(j<ix.length){for(let a=0;a<mods[ix[j]];a++)f([...filt,[ix[j],a]],j+1);return;}
  let A=tab(0,filt),B=filt.every(([i])=>[6,7,8].includes(i))?base1:tab(1,filt),mis=0;
  for(let i=0;i<N;i++){let e=A[i]|B[i];if(e!==all){mis+=29-cntp(e);if(!witness)witness={filt,i,t:vals(all&~e)[0]};}}
  if(mis)bad++;mx=Math.max(mx,mis);worst+=mis;trials++;
 };
 f();return {ix,trials,bad,worst,mx,witness};
}
const c=test([6,7]); if(c.trials!==209||c.worst!==0)throw Error("11/19 cover"); console.log(c);
for (const B of bank) for(const x of B[8].lo) if(x!==0x7fffffff)throw Error("31 projection");
for(let i=1;i<=8;i++) if(!pow(P[i],mods[i]).every((r,j)=>r.every((x,k)=>x===+(j===k))))throw Error("matrix period");
const dyA=pow(32,8),dyB=pow(48,8);if(JSON.stringify(dyA)!==JSON.stringify(dyB))throw Error("dyadic return");
console.log(test([9]));

```

Second, the large-clock period, prime-power and derivative certificate. Integer matrix products in these moduli stay below 2^53; CRT lcm arithmetic is BigInt.

```js
const K=[[5,-5,27,-22],[1,-1,6,-6],[5,-4,29,-20],[1,-1,7,-6]],ps=[2,3,7,5,53,29,11,19,31],P=[16,78,42,40,148876,707280,3660,762,29790];const gcd=(a,b)=>b?gcd(b,a%b):a;
const gg=(a,b)=>b?gg(b,a%b):a,lc=(a,b)=>a/gg(a,b)*b;let L=P.map(BigInt).reduce(lc);
const factor=n=>{let a=[];for(let p=2;p*p<=n;p+=(p===2?1:2))if(n%p===0){a.push(p);while(n%p===0)n/=p;}if(n>1)a.push(n);return a;};
const vp=(x,p)=>{let e=0;for(;x%p===0;x/=p)e++;return e;};
const nz=(x,m)=>(x%m+m)%m;
const pow=(p,m)=>{let A=K.map(r=>r.map(x=>nz(x,m))),X=A.map((r,i)=>r.map((_,j)=>+(i===j)));const prod=(A,B)=>A.map(r=>r.map((_,j)=>nz(r.reduce((s,x,k)=>s+x*B[k][j],0),m)));for(;p;p=Math.floor(p/2),A=prod(A,A))if(p%2)X=prod(X,A);return X};
const id=A=>A.every((r,i)=>r.every((x,j)=>x===+(i===j)));

const cert=[[653,181824635280,240],[691,37998017560,40],[1283,677402248980,60],[1579,1036041780680,40],[1811,537828491892,12],[2459,6093725185960,40],[2467,6173413219320,120],[3253,37326304825360,80],[3467,72241269783960,120],[3547,26381136650280,120],[3803,20917284417048,24]];
for (const [p,N,D] of cert) {
 const fs=[...new Set([...factor(p-1),...factor(p+1),...factor(p*p+1)])];
 if(factor(p)[0]!==p || (p**4-1)%N || L%BigInt(p)===0n || ps.some((r,i)=>vp(N,r)>vp(P[i],r)) || N<=p**3 || !id(pow(N,p)) || fs.some(z=>N%z===0 && id(pow(N/z,p))))throw Error("period or interference "+p);
 if(Number(gg(BigInt(N),L))!==D || BigInt(N/D)*BigInt(p-1)<=2n*BigInt(p)**4n || !pow(N,p*p)[0].slice(1).some(x=>x!==0))throw Error("coset bank "+p);
 ps.push(p);P.push(N);L=lc(L,BigInt(N));
}
console.log(ps);
```
