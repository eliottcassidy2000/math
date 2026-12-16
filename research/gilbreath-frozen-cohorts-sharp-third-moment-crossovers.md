# Three incoming moments first certify the final cohort order at 184,523

**Exact finite envelopes and sharp crossover certificates.** For the frozen shift-30 cohorts, retaining the first three incoming residual-count moments (and the total cohort size) rather than two lets one certify all six comparisons. The slowest is 0-hit over 1-hit: the true crossover is 33,331, three moments first force it at **184,523**, and the two-moment intervals still overlap through 200,000. These are sharp statements about the possible count distributions with the given summaries, not the timing of prime packets.

This extends the [two-moment certificate and exact incoming data](https://github.com/eliottcassidy2000/math/blob/04f6187e3abd1a8532b25c8a7f7214589cd26e69/research/ramanujan-gilbreath-frozen-cohorts-sharp-two-moment-completion-envelopes.md) and its [200,000-cap comparison](https://github.com/eliottcassidy2000/math/blob/c62d5b6b8cc313538234c4a38e0aa2a5067122fe/research/littlewood-gilbreath-sharp-two-incoming-moment-clearance.md). It is distinct from the [sharp product bound among Poisson–binomial parameters](https://github.com/eliottcassidy2000/math/blob/4720f6b9870627704abcda729fabaddb1eaf73b9/research/gilbreath-clean-tail-sharp-two-moment-clearance.md): incoming mixtures here need not have real-rooted count polynomials.

## The two four-point extremizers

Write h(j) for the probability that the clean tail clears j specified sites. By applying inclusion–exclusion to the same categorical draws, (-1)^r times its r-th forward difference at j is the chance that those j sites clear and r further named sites survive. In particular fourth forward differences are nonnegative. Fourth divided differences at any integer knots are then nonnegative by repeated insertion of an interior integer knot (each step is a positive weighted average, reducing to consecutive knots).

A cubic interpolant at two adjacent pairs {a,a+1,b,b+1} is a **minorant** on the integer support: the interpolation remainder is a fourth divided difference times (j-a)(j-a-1)(j-b)(j-b-1), nonnegative there. A cubic interpolant at {0,c,c+1,M} is a **majorant**: now j(j-c)(j-c-1)(j-M) is nonpositive on 0,...,M. Thus any nonnegative moment-matching law on the appropriate four knots attains the sharp bound, independently of the tail. The Lagrange weights are expectations of the usual cubic cardinal polynomials, so they use exactly the first three moments and total mass. For each of these cohorts the successful supports, with M=11−g, are {M−3,M−2,M−1,M} below and {0,M−2,M−1,M} above. Positivity and moment equality are checked exactly.

| Comparing | First cap forced by three moments | Actual crossover |
|---|---:|---:|
| 0 over 1 | 184,523 | 33,331 |
| 0 over 2 | 8,317 | 1,231 |
| 0 over 3 | 2,087 | 547 |
| 1 over 2 | 7,127 | 499 |
| 1 over 3 | 1,759 | 373 |
| 2 over 3 | 2,371 | 313 |

The lower-minus-upper coefficient sequence for each comparison has a single sign change, from negative to positive. The [clean-tail likelihood-ratio order](https://github.com/eliottcassidy2000/math/blob/b187fe17fec43501cc36ad88a006f0f3dc0fff17/research/gilbreath-clean-tail-total-positivity-and-two-cohort-reversals.md) thus preserves each certified lead at all later full cutoffs: the positive terms all have larger j than the negative terms. On every earlier cutoff where the sharp intervals do not certify the lead, the displayed extremal laws are feasible witnesses for the ambiguity. The [equal-mean hazard atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/9bbcf05c433fad0f06dbb56e3218135b75fb8871/abstract-concepts/equal-mean-wheel-hazard-balancing.md) gives the related perspective that success depends on what count enters a tail, not merely on its mean.

## Exact replay

The cohort counts, subset inversion, and clean kernel below are from the pinned two-moment replay; the four-knot envelope and comparison are new. No numerical roots or floating-point probabilities enter the check.

```js
const U=[338,344,345,347,348,350,354,357,359,362,363];
const frozen=[[0,48550776],[1,1289040],[32,11634408],[33,225360],[256,2427384],[288,764856],[512,7704984],[513,201840],[544,763032],[768,512136],[800,78504]];
const E=[0,30,62,99,137,167,215,245,275,305,335,365], P=[];
for(let p=2;p<=184523;p++)if(P.every(q=>q*q>p||p%q))P.push(p);
const pc=n=>{let v=0;while(n){n&=n-1;v++;}return v;};
const full=(1<<U.length)-1;
const aOf=p=>p-new Set(E.map(x=>x%p)).size;
const legal=p=>U.reduce((m,u,i)=>m|((E.some(e=>(u-e)%p===0)?0:1)<<i),0);
let A=Array(full+1).fill(1n);
for(let p of P)if(p>223&&p<=359){
 const a=aOf(p),b=legal(p);
 A=A.map((v,s)=>v*BigInt(a-pc(s&b)));
}
const W=Array.from({length:4},()=>Array(U.length+1).fill(0n));
for(const [cleared,wt] of frozen){
 const m=full^cleared,Z=A.slice();
 for(let b=1;b<=full;b<<=1)if(b&m)
   for(let s=m;;s=(s-1)&m){if(!(s&b))Z[s]-=Z[s|b];if(!s)break;}
 for(let s=m;;s=(s-1)&m){W[pc(cleared)][pc(s)]+=BigInt(wt)*Z[s];if(!s)break;}
}


const gg=(a,b)=>{if(a<0n)a=-a;if(b<0n)b=-b;while(b)[a,b]=[b,a%b];return a;};
const lcm=(a,b)=>a/gg(a,b)*b;
function extremes(w,M){
 const moment=Array.from({length:4},(_,k)=>w.reduce((s,x,j)=>s+x*BigInt(j)**BigInt(k),0n));
 function weights(H){
  const rows=H.map((x,i)=>{
   let D=1n,P=[1n];
   for(let j=0;j<4;j++)if(i!==j){
    const y=BigInt(H[j]);D*=BigInt(x)-y;
    P=[...P.map((p,k)=>(P[k-1]??0n)-y*p),P.at(-1)];
   }
   const n=P.reduce((s,p,j)=>s+p*moment[j],0n);
   return D>0n?[n,D]:[-n,-D];
  });
  if(rows.some(([x])=>x<0n))return null;
  const q=rows.reduce((z,[n,d])=>lcm(z,d),1n);
  return {q,h:H.map((j,i)=>[j,rows[i][0]*(q/rows[i][1])])};
 }
 let L=null,U=null;
 for(let a=0;a+1<=M;a++)for(let b=a+2;b+1<=M;b++)L??=weights([a,a+1,b,b+1]);
 for(let j=1;j+1<M;j++)U??=weights([0,j,j+1,M]);
 if(!L||!U)throw Error("no envelope");
 return [L,U];
}
const LU=W.map((w,i)=>extremes(w,11-i));
const f=Array(12).fill(0n);f[0]=1n;
const dot=({q,h})=>[h.reduce((s,[j,w])=>s+w*f[j],0n),q];
const ahead=([a,q],[b,r])=>a*r>b*q;
const hits=new Map,last=new Map,sw=[];
for(const p of [359,...P.filter(p=>p>359)]){
 if(p!==359)for(let j=11;j>=0;j--)f[j]=BigInt(p-12-j)*f[j]+(j?BigInt(j)*f[j-1]:0n);
 const Z=LU.map(X=>X.map(dot));
 for(let a=0;a<4;a++)for(let b=a+1;b<4;b++){
  const id=a+","+b,v=ahead(Z[a][0],Z[b][1])?1:ahead(Z[b][0],Z[a][1])?-1:0;
  if(last.get(id)!==v){last.set(id,v);sw.push([a,b,p,v]);}
  if(v===1&&!hits.has(id))hits.set(id,p);
 }
}

for(let a=0;a<4;a++)for(const {q,h} of LU[a])for(let k=0;k<=3;k++){
 const x=h.reduce((z,[j,w])=>z+w*BigInt(j)**BigInt(k),0n);
 const y=W[a].reduce((z,w,j)=>z+w*BigInt(j)**BigInt(k),0n);
 if(x!==q*y)throw Error("not the same moments");
}
for(let a=0;a<4;a++)for(let b=a+1;b<4;b++){
 const [L]=LU[a],[,U]=LU[b],D=Array(12).fill(0n);
 for(const [j,x] of L.h)D[j]+=x*U.q;
 for(const [j,x] of U.h)D[j]-=x*L.q;
 let plus=false;
 for(const x of D){if(x>0n)plus=true;if(x<0n&&plus)throw Error("not one crossing");}
 if(!plus)throw Error("no positive term");
}
if([...hits.values()].join()!=="1759,2087,2371,7127,8317,184523")throw Error("caps");
```

No prime-tuple model is assumed.
