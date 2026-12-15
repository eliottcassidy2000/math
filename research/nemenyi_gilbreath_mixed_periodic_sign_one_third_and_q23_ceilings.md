# Mixed q-periodic Gilbreath signs: a one-third saving and exact residue ceilings

For a packet of consecutive primes above an odd prime q, suppose every first-fold absolute half-gap difference has the same **nonzero** residue mod q and its strict signs run along a mixed q-periodic word. In that class the input-prime count is at most
```
q² − (1/3 + o(1)) q^(3/2).
```
This improves the constant 1/4 in the [phase-turn estimate](https://github.com/eliottcassidy2000/math/blob/6ed2c81f7364de9b8feb41f52bd8106b99be0246/research/gilbreath-mixed-periodic-sign-phase-turn-bound.md). A separate exact enumeration gives maximum signed lengths 185, 222, and 326 for q=17,19,23 in the residue model. A true consecutive-prime sieve through 50 million reaches signed length 10 at q=5 and q=7, not their respective residue ceilings 16 and 33. Periodicity, flatness, and the nonzero residue are all hypotheses. Nothing here bounds uncontrolled signs or proves the infinite leading-one wall.

## The improved bound: a turn into a straight run has only one possible sign

Use the [phase formula](https://github.com/eliottcassidy2000/math/blob/38822fed9d8858ff752229e6019fd49965111af2/research/gilbreath_periodic_sign_flat_residue_discriminant_test.md): write the scaled prime residues at phase j in block k as D_j+A_jk, where A_j=B_q+Cj and C is the nonzero sign sum mod q. At all phases but one, record the zero's block index k_j. If t input terms survive before the first zero, then every recorded k_j lies in the interval from floor(t/q) to q−1. Its width is n=q−1−floor(t/q). If 2n≥q the bound below is automatic, so assume 2n<q.

For consecutive legal increments a=k_(j+1)−k_j and b=k_(j+2)−k_(j+1), the three zero indices lie in an interval of width n. Thus |a|,|b|,|a+b|≤n: the integer pairs occupy a hexagon, not the whole square. The identity
```
A_j(b−a)+2Cb = −σ_j
```
assigns each genuine turn a≠b and each sign to at most one phase. The hexagon contains 3n²+3n+1 pairs; remove its 2 floor(n/2)+1 diagonal pairs. Hence there are at most 6n²+6n−4 floor(n/2) turning triples.

A straight triple has b=a=d with 2Cd=±1, so eligible increments are at most two opposites ±D, 1≤D≤n. At a turn entering such a straight run, with outgoing increment d, the sign **cannot** be −2Cd: that would force A_j=0 on a legal triple. Thus each incoming a offers only one possible entrance phase, not two. If d is positive the run starts at a height at least max(a,0) above the lower endpoint of the interval; if negative it starts at least max(−a,0) below the upper endpoint. Charge this entrance at most (n−max(sign(d)a,0))/D straight triples. Summing over all a from −n to n, for both directions, gives at most (3n²+n)/D≤3n²+n. There are also at most two initial straight runs at the starts of the phase segments, contributing at most 2n. With at least q−5 legal triples altogether this proves
```
q−5 ≤ 9n²+9n−4 floor(n/2).
```
It follows that n≥(1/3−o(1))√q, and the first-zero estimate t≤q²−qn−1 gives the claim.

## Exact circular search: remove one sign symmetry and two position symmetries

Rotate each mixed word so its unique exceptional phase is j=0, i.e. B_q=0. Negate the word and both seed coordinates if needed so that the number of plus signs is at most (q−1)/2. Every mixed rotation orbit has size q, and the complement cannot have the same plus count. Exactly (2^q−2)/(2q) canonical masks remain.

If the initial residue x=0, phase zero vanishes once per block and no zero-free gap exceeds q. Otherwise phase zero never vanishes. At v=0 the one zero in every other phase is in block
```
k_j = −(x+B_j)/(Cj) mod q.
```
Changing v adds a constant to every k_j, merely rotating all zero positions by a multiple of q around the q²-cycle. Thus no slope seeds need enumeration: visit x≠0 and find the largest circular gap between zero positions. Only the first and last zero in a block matter since some gap exceeds q (there are q−1 zeros); a zero-to-zero gap G supports G−1 nonzero input residues, or G−3 signs. This is why the cyclic optimization legitimately includes rotations that change the sign-template origin. Each displayed maximizing gap was also checked directly in the second-difference recurrence.

| q | Canonical masks | Largest zero gap | Residue sign ceiling | Actual sign ceiling through 50,000,000 | Earliest actual maximum start |
|---:|---:|---:|---:|---:|---:|
| 3 | 1 | 8 | 5 | 5 | 4,297 |
| 5 | 3 | 19 | 16 | 10 | 16,140,587 |
| 7 | 9 | 36 | 33 | 10 | 18,655,243 |
| 11 | 93 | 83 | 80 | no complete mixed period | — |
| 13 | 315 | 113 | 110 | no complete mixed period | — |
| 17 | 3,855 | 188 | 185 | no complete mixed period | — |
| 19 | 13,797 | 225 | 222 | no complete mixed period | — |
| 23 | 182,361 | 329 | 326 | no complete mixed period | — |

Both new actual witnesses have common residue 1. The q=5 sign word is `-+--+-+--+`; the q=7 word is `---++-+---`. At q=23, one canonical maximizing mask has value 4620376 (bit i is the plus mark at position i), x=20, v=0, and consecutive zero addresses 422 and 751 on the lifted periodic sequence. This certifies a residue witness, not a proof of its realization by primes.

## JavaScript replay

```js
function bestPeriodic(q){
 const split=q>>1, lmax=1<<split, hmax=1<<(q-split);
 const A=new Uint8Array(lmax),B=new Uint8Array(hmax),
       CA=new Uint8Array(lmax),CB=new Uint8Array(hmax);
 for(let i=1;i<lmax;i++){const b=i&-i,j=31-Math.clz32(b);A[i]=(A[i^b]+q-1-j)%q;CA[i]=CA[i^b]+1;}
 for(let i=1;i<hmax;i++){const b=i&-i,j=31-Math.clz32(b);B[i]=(B[i^b]+q-1-j-split)%q;CB[i]=CB[i^b]+1;}
 const mod=x=>((x%q)+q)%q, inv=new Uint8Array(q);
 for(let i=1;i<q;i++)for(let j=1;j<q;j++)if(i*j%q===1){inv[i]=j;break;}
 const bval=new Int16Array(q),mult=new Uint8Array(q),low=new Uint8Array(q),high=new Uint8Array(q);
 let masks=0,best=0,arg=null,ties=0,typ=0;
 for(let HH=0;HH<hmax;HH++)for(let LL=0;LL<lmax;LL++){
  const count=CA[LL]+CB[HH];
  if(!count||count>q>>1||((A[LL]+B[HH])%q))continue;
  const w=HH*lmax+LL,C=mod(2*count), cinv=inv[C];masks++;
  let y=0,v=0,top=0;
  for(let j=0;j<q;j++){bval[j]=mod(y);y+=v;v+=((w>>j)&1)?1:-1;mult[j]=mod(-cinv*inv[j]);}
  if(mod(y))throw Error("wrong rotation");
  for(let x=1;x<q;x++){
   low.fill(q);high.fill(0);
   for(let j=1;j<q;j++){
    const k=(mult[j]*(x+bval[j]))%q;
    if(low[k]===q)low[k]=j;high[k]=j;
   }
   let prev=-1,first=-1;
   function take(a,b){const gap=b-a;if(gap>top)top=gap;
    if(gap>best){best=gap;arg={w,x,a,b};ties=0;typ=0;}
    if(gap===best)ties++;
   }
   for(let k=0;k<q;k++)if(low[k]!==q){
    let curr=k*q+low[k];
    if(first<0)first=curr;else take(prev,curr);
    prev=k*q+high[k];
   }
   take(prev,first+q*q);
  }
  if(top===best)typ++;
 }
 if(masks!==(2**q-2)/(2*q))throw Error([q,masks]);
 return {q,masks,bestSigns:best-3,zeroGap:best,arg,ties,typ};
}
function actual(limit,qs){
 const N=Math.floor((limit-1)/2), mark=new Uint8Array(N+1);
 for(let p=3;p*p<=limit;p+=2)if(!mark[p>>1])for(let j=p*p>>1;j<=N;j+=p)mark[j]=1;
 const state=qs.map(q=>({q,R:new Int8Array(q),flat:0,period:0,last:-1,best:0,a:null,ties:0}));
 const P=new Float64Array(1024);
 let p0=0,p1=0,i=-1,oldSign=0,run=0;
 for(let p=3;p<=limit;p+=2)if(!mark[p>>1]){
  i++;P[i%1024]=p;
  if(i>=2){
   const diff=(p-2*p1+p0)/2,sg=Math.sign(diff),a=Math.abs(diff),j=i-2;
   run=sg===oldSign?run+1:1;oldSign=sg;
   for(const s of state){
    const q=s.q,res=a%q,c=j%q;
    if(p0<=q||!res||!sg){s.flat=j+1;s.last=-1;}
    else{if(res!==s.last)s.flat=j;s.last=res;}
    if(j>=q&&sg!==s.R[c])s.period=j-q+1;
    s.R[c]=sg;
    const k=j-Math.max(s.flat,s.period)+1;
    if(k>=q&&run<q&&k>=s.best){
     if(k>s.best){
      s.best=k;s.a=Array.from({length:k+2},(_,h)=>P[(i-k-1+h)%1024]);s.ties=0;
     }
     s.ties++;
    }
   }
  }
  p0=p1;p1=p;
 }
 return state.map(({q,best,a,ties})=>({q,best,a,ties}));
}
const Q=[3,5,7,11,13,17,19,23], z=Q.map(bestPeriodic);
if(z.map(r=>r.bestSigns).join()!=="5,16,33,80,110,185,222,326")throw Error("residue ceiling");
for(const r of z){
 let x=r.arg.x,y=x,L=[x,x];
 for(let t=0;t<r.arg.b-1;t++){
  const s=(r.arg.w>>(t%r.q))&1?1:-1,w=((2*y-x+s)%r.q+r.q)%r.q;
  L.push(w);x=y;y=w;
 }
 if(L[r.arg.a]||L[r.arg.b]||L.slice(r.arg.a+1,r.arg.b).includes(0))throw Error("direct recurrence");
}
const p=actual(50_000_000,Q);
if(p.map(r=>r.best).join()!=="5,10,10,0,0,0,0,0"||
 p.filter(r=>r.a).map(r=>r.a[0]).join()!=="4297,16140587,18655243")throw Error("prime sieve");
```

In the sieve, a zero or changed first-fold residue resets its flat left endpoint. A disagreement with the sign q places back moves the earliest permissible periodic start just past the older sign. A period is counted only once q signs are present and they are not all identical. The archived [residue-to-Pascal translation](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/prime-residue-or-pascal-pulse.md) provides a complementary check: retaining a residue-switch word controls only the projected tape, whereas the sharpened turn bound needs the signs at named consecutive phases.
