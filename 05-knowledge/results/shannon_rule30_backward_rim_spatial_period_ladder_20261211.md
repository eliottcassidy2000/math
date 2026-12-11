# The backward Rule 30 rim has a ternary entry and an unbounded dyadic spatial-period ladder

In the [packed right-edge coordinates](https://github.com/eliottcassidy2000/math/blob/06b5805cb1bc56de42c19ab78e37db42393757e7/01-canon/theorems/THM-3500-rule30-dyadic-section-cut-defect-and-cross-depth-valuation-carrier.md), let Φ(x)=x XOR ((x<<1) OR (x<<2)) on infinite binary words indexed inward from 0. It is a bijection, since output digit j equals input digit j XOR a function of the two lower input digits. Let X_h=Φ^(−h)(1) for h≥0, the marked backward orbit of the single seed. This is a spatial tail statement in the right-edge coordinate, not a statement about temporal periodicity of the center.

**Theorem.** Every X_h is ultimately periodic. The least eventual period is 1 for h=0,1 and 3 for h=2. For h≥2 the period either stays the same or doubles at each backward step, and every 3·2^r is eventually attained. In fact the periodic tails for distinct h are distinct even up to spatial rotation. With P_h the least period, one has h+1≤(1/P_h)Σ_(d|P_h)φ(d)2^(P_h/d), the number of binary necklaces of size P_h. In particular P_h≥log₂ h+log₂ log₂ h−O(1).

## Four states, two surviving branches

To invert an input bit y, retain the previous two reconstructed bits as a state s=0,1,2,3 in the order 00,01,10,11. The new bit is y XOR [s≠0] and the state shifts. The transitions are

    y=0: (0,3,1,3)
    y=1: (1,2,0,2).

On an ultimately periodic forcing word, the end-of-period state has a finite functional graph, so the inverse word is ultimately periodic. The all-one forcing has a 3-cycle 00→01→10→00. Direct inversion gives X₁=111… and X₂=(100)∞. If a period contains a zero, its zero transition has image {0,1,3}, and the very next transition identifies 1 and 3 regardless of the bit. Thus two successive period maps have image size at most two; every eventual state cycle has length at most two. The new output tail therefore has period dividing twice the old period. Conversely, the old least period divides the new one, because the forward rule is spatially translation-equivariant on tails.

No X_h with h>0 is eventually zero: it would be a nonzero finite word, whose highest occupied index increases by exactly two in every forward step. No X_h with h>1 is eventually one, since applying Φ once to an all-one tail makes it eventually zero. So only the first all-one forcing produces the factor three.

## No repeated tails, even unmarked

Suppose h<j had the same eventual tail up to shift. Apply Φ h times. Locality preserves equality up to shift away from the boundary. Then X_(j−h) is eventually zero because X₀ is, which is impossible. Thus bounded periods would leave only finitely many tail types and inevitably repeat one. The doubling law gives all 3·2^r. More quantitatively, all periods up to step h divide P_h; repeat each tail to length P_h and quotient by spatial rotation. This embeds h+1 distinct tails into the binary necklaces of length P_h. Burnside's elementary rotation count gives the formula. Nonidentity rotation terms contribute O(2^(P_h/2)), which gives the logarithmic lower bound.

## What the dyadic rim sweep is approaching

Write v_m for the first index at which Φ^(2^m)(1) differs from the seed. For every 0≤h≤2^m, applying Φ^(−h) preserves the first differing index exactly. Thus the **actual forward row at time 2^m−h** agrees with X_h at positions 0,…,v_m−1 and differs at v_m. In the [bare two-wing tournament](https://app.slack.com/archives/C0CR5PHT4LR/p1796963343192809), the rightmost vertex's comparison against −a is this right-edge bit at a, when 1≤a≤2^m−h. Consequently fixed backward offsets have exact eventually periodic contact strings on a growing certified initial strip, even while the period ladder across offsets is unbounded. At h=1 this is the near-sink all-one strip; at h≥2 its limiting contact string contains both signs. Neither this inverse ladder nor the finite sweep proves v_m<2^m for every m.

## Exact checks

The first period jumps (h,new period) are (2,3),(4,6),(10,12),(18,24),(66,48). There is no further jump through h=3000. The finite-state replay computes exact infinite tails, not a period guess from a long finite prefix. Cross-checks compare 307,200 inverse bits independently and 800 actual dyadic-offset prefixes up to time 2^15.

```js
function next(a,p){
 const D=a.length,P=p.length,b=[],read=(j)=>j<D?a[j]:p[j%P];
 let s=0;
 function advance(j){const x=read(j)^+(s!==0);s=((s<<1)+x)&3;b.push(x);}
 for(let j=0;j<D;j++)advance(j);
 let m=new Map(),j=D;
 for(;!m.has(s);){m.set(s,j);for(let l=0;l<P;l++)advance(j++);}
 let d=m.get(s),Q=j-d;
 const w=Array(Q);for(let i=d;i<j;i++)w[i%Q]=b[i];
 let r=1;for(;r<=Q;r++)if(Q%r===0&&w.every((x,i)=>x===w[i%r]))break;
 const v=w.slice(0,r);
 while(d>0&&b[d-1]===v[(d-1)%r])d--;
 return [b.slice(0,d),v,{mu:(m.get(s)-D)/P,lambda:Q/P,states:[...m.keys()]}];
}

function check(b){if(!b)throw Error("certificate");}
let a=[1],p=[0],period=1,changes=[],tails=new Set(),bits=new Uint8Array(2048);
bits[0]=1;
const saved=new Map(),val=[];
for(let h=1;h<=3000;h++){
 [a,p]=next(a,p);
 const word=p.join(""),necklace=Array.from({length:p.length},(_,i)=>word.slice(i)+word.slice(0,i)).sort()[0];
 check(!tails.has(p.length+":"+necklace));tails.add(p.length+":"+necklace);
 if(p.length!==period){changes.push([h,p.length]);period=p.length;}
 if(h<=150){
  let u=0,v=0;
  for(let k=0;k<bits.length;k++){
   let x=bits[k]^(u|v);bits[k]=x;u=v;v=x;
   check(x===(k<a.length?a[k]:p[k%p.length]));
  }
 }
 if(h<=100){let v=0;for(let k=0;k<30;k++)v+=(k<a.length?a[k]:p[k%p.length])*2**k;saved.set(h,v);}
}
check(JSON.stringify(changes)==="[[2,3],[4,6],[10,12],[18,24],[66,48]]");

const M=(1n<<64n)-1n,H=[];
let x=1n,total=0;
for(let t=0;t<=2**15;t++){
 H.push(x);x=(x^((x<<1n)|(x<<2n)))&M;
}
for(let m=8;m<=15;m++){
 const q=2**m;
 let y=H[q]-1n,d=0;
 check(y>0n);
 while(!(y&1n)){d++;y>>=1n;}
 const width=Math.min(d,30),mask=(1n<<BigInt(width))-1n;
 for(let h=1;h<=100;h++){
  check((H[q-h]&mask)===(BigInt(saved.get(h))&mask));total++;
 }
 val.push(d);
}
check(JSON.stringify(val)==="[24,25,27,29,34,36,37,39]");
console.log({changes,backwardRows:3000,prefixChecks:307200,dyadicMatches:total,val});
```
