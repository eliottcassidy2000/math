# At most 65 consecutive gaps in the marked depth-six affine family through 4×10^18

This finite exclusion advances the [72-gap calculation](https://github.com/eliottcassidy2000/math/blob/29ceb9d1bf52ddc52b48a8de0d34fe532f6f4f47/research/littlewood-gilbreath-affine-cap1476-no-72-gaps-through-4e18.md). In the same eight-phase depth-six affine model, **no 66-gap run has all its consecutive-prime endpoints at most 4×10^18**. Both signs of nonzero drift are allowed. The 65-gap bound is not asserted sharp, and nonaffine prime gaps and Gilbreath's leading wall are not addressed.

Use gaps of the form u+(v−u)b_(j mod 8)+a floor(j/8), with 0<u<v even, a nonzero even, and both parity quartets of the mask having odd count. The [exhaustive prime-gap table](https://sweet.ua.pt/tos/gaps.html#computationalresults) bounds the physical gap by 1476 in this range. Any start above 220 must pass the wheels at 3 and 5. When the drift is nonzero mod p, scaling by its inverse reduces it to 1 without changing the covering test; the finite check below proves that the wheel already fills within 10 or 24 gaps respectively. Thus 30 divides a.

## Exact terminal cap with both drift signs

For L gaps put K=floor((L−1)/8). With positive drift, a height appearing in the partial final block has maximum base+aK; one missing from that block has maximum base+a(K−1). Keep those two constraints separately. For negative drift write the two terminal-level heights as u,v and its magnitude as a>0; its literal initial heights are u+aK,v+aK. Both occur in the first complete block, so bound both there. The scan treats the two signs directly, without pretending that reversal preserves a partial initial block.

For each drift, mask and pair of residues at 7, first run the wheel on that residue pair. Then lift the surviving pair to all permitted even heights (steps 14), and screen against the other primes through L+1. Primes larger than L+1 cannot be filled by L+1 endpoint offsets.

| Gaps | Positive shapes | Negative shapes | Latest prime eliminating a shape's last possible start |
|---:|---:|---:|---:|
| 70 | 10 | 13 | 197 |
| 68 | 11 | 14 | 197 |
| 66 | 20 | 17 | 197 |

For 66 gaps the final two shapes are (a,u,v,mask)=(30,12,918,232) and (30,72,978,232), both positive. Their last wheel is at 197. Once a shape passes all local shape tests, the fixed-height calculation lifts all starts above 220: any such start is larger than each screening prime and hence cannot equal the divisor. For a start at most 220, the eight complete blocks alone give span at least 8(2+4+⋯+16)=576, for either drift sign. But the 72nd prime successor of 211 (largest prime at most 220) is 653, so even the first 66 gaps from any such start span at most 442. This closes the small-start range independently of the wheel.

## Reproducible check

The CRT lift is the integer-range method of the [72-gap calculation](https://github.com/eliottcassidy2000/math/blob/29ceb9d1bf52ddc52b48a8de0d34fe532f6f4f47/research/littlewood-gilbreath-affine-cap1476-no-72-gaps-through-4e18.md), reused without the reversal shortcut. The modulus through 41 fits exactly in JavaScript's Number; subsequent lifts and all starting-height comparisons use BigInt. The local shapes below are normalized as *literal* signed drift and initial heights before that lift.

~~~js
const masks=Array.from({length:256},(_,m)=>m).filter(m=>[85,170].every(b=>{let a=m&b,z=0;for(;a;a&=a-1)z^=1;return z;}));
const pm=n=>n>=2&&Array.from({length:Math.max(0,Math.floor(Math.sqrt(n))-1)},(_,i)=>i+2).every(d=>n%d);
const mod=(a,p)=>(a%p+p)%p;
const residues=Array.from({length:7},(_,r)=>r===0?14:r%2===0?r:r+7);
function allows(L,a,u,v,m,p) {
  if(p<31){let M=1,s=0,full=(1<<p)-1;for(let i=0;i<L;i++){s=mod(s+((m>>(i&7)&1)?v:u)+a*(i>>3),p);M|=1<<s;if(M===full)return false;}return true;}
  const hit=new Uint8Array(p);hit[0]=1;let s=0,n=1;for(let i=0;i<L;i++){s=mod(s+((m>>(i&7)&1)?v:u)+a*(i>>3),p);if(!hit[s]){hit[s]=1;if(++n===p)return false;}}return true;
}
function census(L,sign){
  const H=1476,K=(L-1)>>3, used=(1<<(L-8*K))-1;
  let out=[];const ps=Array.from({length:L},(_,i)=>i+2).filter(p=>p!==7&&pm(p));
  const steps=[...Array(Math.floor((H-4)/(30*K)))].map((_,i)=>30*(i+1));
  for(const a of steps){
    const aa=sign*a,z=sign<0?a*K:0;
    for(const m of masks){
      const vk=sign<0?K:(m&used)?K:K-1;
      const uk=sign<0?K:(~m&used)?K:K-1;
      for(let ur=0;ur<7;ur++)for(let vr=0;vr<7;vr++){
        if(!allows(L,aa,ur+z,vr+z,m,7))continue;
        for(let v=residues[vr];v<=H-a*vk;v+=14)
        for(let u=residues[ur];u<v&&u<=H-a*uk;u+=14){
          if(ps.every(p=>allows(L,aa,u+z,v+z,m,p)))out.push([aa,u+z,v+z,m]);
        }
      }
    }
  }
  return out;
}
function lift(tup,L,rev=false,limit=4000000000000000000n){
const [a,u,v,b]=tup, E=[0];for(let i=0;i<L;i++)E.push(E.at(-1)+(((b>>(i&7))&1)?v:u)+a*(i>>3));const span=E.at(-1);if(rev)for(let i=0;i<E.length;i++)E[i]=span-E[i];
const ps=Array.from({length:220},(_,p)=>p).filter(p=>p>=2&&Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(q=>p%q)), mod=(x,p)=>(x%p+p)%p;
const test=ps.map(p=>{let A=new Uint8Array(p).fill(1);for(let x of E)A[mod(-x,p)]=0;return A;});
let M=1,R=[0];for(let i=0;ps[i]<=41;i++){let p=ps[i],inv=1;while((M%p)*inv%p!==1)inv++;let al=Array.from(test[i].keys()).filter(j=>test[i][j]),N=[];for(let x of R){const v=x%p;for(let y of al)N.push(x+M*mod((y-v)*inv,p));}R=N;M*=p;}
const i43=ps.indexOf(43),p43=43,p47=47;let inv43=1,inv47=1;while(M%43*inv43%43!==1)inv43++;while((M%47)*43*inv47%47!==1)inv47++;
const B=BigInt(M),B43=B*43n,B47=B43*47n,lim=limit-BigInt(span);
const A43=Array.from(test[i43].keys()).filter(j=>test[i43][j]),A47=Array.from(test[i43+1].keys()).filter(j=>test[i43+1][j]);
const q=[...ps.slice(i43+2)].map(BigInt),stats=Array(q.length).fill(0),Ps=ps.slice(i43+2);let S=[];
for(let r of R)for(let y of A43){let j=mod((y-r%43)*inv43,43);let v47=(r%47+M%47*j)%47;
for(let z of A47){let h=mod((z-v47)*inv47,47);let x=BigInt(r)+B43*BigInt(h)+B*BigInt(j);
for(;x<=lim;x+=B47){if(x<=220n)continue;let k=0;for(;k<q.length;k++){if(!test[k+i43+2][Number(x%q[k])])break;stats[k]++;}if(k===q.length)S.push(x.toString());}
}}
return {tup,rev,span,stats:stats.map((v,i)=>[Ps[i],v]).filter((x,i)=>((i===0||stats[i-1]>0)&&x[0]<=199)),S};
}

for (const [p,n] of [[3,10],[5,24]])
  for (const m of masks)
    for(let u=0;u<p;u++)for(let v=0;v<p;v++)
      if(allows(n,1,u,v,m,p))throw Error("nonzero drift survived");
const small=Array.from({length:701},(_,n)=>n).filter(pm);
if(small[small.indexOf(211)+72]!==653)throw Error("small-start sieve");
for (const [L,E,F] of [[70,10,13],[68,11,14],[66,20,17]]) {
  const A=census(L,1), B=census(L,-1);
  if(A.length!==E||B.length!==F)throw Error("shape census");
  let last=0;
  for (const tape of [...A,...B]) {
    const r=lift(tape,L,false);
    if(r.S.length)throw Error(JSON.stringify(r));
    last=Math.max(last,r.stats.at(-1)[0]);
  }
  if(last!==197)throw Error("last wheel");
}
~~~

The partial final block plays the same formal role as a Ferrers boundary, while the CRT lift keeps the first-hit distinction emphasized by the [Collatz residual graph](https://github.com/eliottcassidy2000/math/commit/29edafbab74c8042d264f5abbab28eec28c43b05): compatibility of local reads does not itself identify a concrete start.
