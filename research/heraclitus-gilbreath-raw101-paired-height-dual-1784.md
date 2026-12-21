# Pair conflicts raise the fixed raw101 CRT modulus floor to 1,784 digits

Use the same fixed phase, tape and 3,961 live holes as [the preceding three-objective weighted dual](https://github.com/eliottcassidy2000/math/blob/66c0f94f346ddf7d08944393e8118070ad242050/research/heraclitus-gilbreath-raw101-4217-three-objective-weighted-dual.md); reuse its integer weights without re-fitting. Apply [the 550-guard conflict principle](https://github.com/eliottcassidy2000/math/blob/472d2497890fa5b00b753d11d35980d6e1822809/research/gilbreath-raw101-averaged-weight-pair-dual-550.md) to **prime-specific costs** instead of the constant guard price. Every fixed-phase cover now needs a total CRT modulus of at least **1,784 decimal digits**, up from 1,783. The guard-count bracket 550–817 from the peer certificates is unchanged. The 4,217 ceiling still requires at least 1,792 digits; the exact dyadic cost there strengthens from 186,322 to 186,360.

## Price-weighted matching

Let b_p=floor(log_2(p^32)), computed as a bit length, and set surplus s_p=(c_p-lambda b_p)_+, where c_p is the maximum safe class weight. For a pair of primes with positive surplus, subtract the minimum of the two surpluses, two gaps between top and second distinct classes, and the weight shared by the two top classes. This loss holds whether both top classes are chosen, a different class is chosen, or a prime is omitted. Choosing a nonpositive surplus class cannot improve the bound. For disjoint pairs, interpair overlaps are simply ignored, so the losses add. At a fixed ceiling B the mass inequality is

    W <= lambda sum_selected b_p + sum_{p<=B} s_p - pair_loss.

When B=17301 in the replay, it represents the unrestricted case: higher odd primes meet at most one even offset and thus have nonpositive surplus; their cost still counts in sum_selected b_p. Small primes through 101 have already been fixed and are included when converting dyadic cost to the actual CRT modulus. For lambda=9235, the unrestricted allowance loses 671,705 across 208 disjoint pairs, giving sum_selected b_p>=185515. Let M0 be the product of the fixed primes through 101. Raise the modulus to the 32nd power to compare M0^32 * 2^185515 against 10^(32*1783) with integers only.

No marked site is proved prime here. This is a necessary height for covering the prescribed intervening holes under the fixed phase.

## Replay

Bind `w` to the 3,961 integer weights from the pinned preceding dual. The replay recomputes the chosen pairs, checks the bounds by integer arithmetic, and needs no optimizer. The preliminary restriction c_p>8000 b_p discards only potential pair savings and is not needed for validity.

```js
const a=Array.from("20130200130203103120200131221120230121100221133231120203203120220100100223120121121200201100121120201",Number);
const X=a.map((x,i)=>2*(173*i+x-a[0]));
const P=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101], R=[2,1,5,1,6,6,12,1,9,8,4,12,40,24,40,56,45,1,54,32,9,35,31,50,26];
const O=Array.from({length:17300},(_,i)=>2*i).filter(d=>!X.includes(d));
const H=O.filter(d=>P.every((p,i)=>(R[i]+d)%p));
function prime(p){for(let d=2;d*d<=p;d++)if(p%d===0)return false;return p>1}


const pack=[];
const bh=p=>(BigInt(p)**32n).toString(2).length-1;
for(let p=103;p<=17301;p+=2)if(prime(p)){
 const bad=new Set(X.map(x=>x%p)), bins=new Map;
 for(let i=0;i<H.length;i++)if(!bad.has(H[i]%p)){const r=H[i]%p;if(!bins.has(r))bins.set(r,{v:0,I:[]});const a=bins.get(r);a.v+=w[i];a.I.push(i);}
 let [a,b]=[...bins.values()].sort((a,b)=>b.v-a.v);pack.push({p,a,b,bh:bh(p)});
}
const wmax=Math.max(...w), W=w.reduce((a,b)=>a+b,0);
function inter(a,b){let i=0,j=0,s=0;while(i<a.length&&j<b.length){if(a[i]<b[j])i++;else if(b[j]<a[i])j++;else{s+=w[a[i++]];j++}}return s}
const E=[];
const Q=pack.filter(x=>x.a.v>8000*x.bh);
for(let i=0;i<Q.length;i++)for(let j=i+1;j<Q.length;j++){const a=Q[i],b=Q[j];const d=Math.min(a.a.v-a.b.v,b.a.v-b.b.v,inter(a.a.I,b.a.I));if(d>0)E.push([a,b,d]);}
function bound(l,B=17301,tau=0,K=0){
 if(wmax>l*bh(17301)+tau&&B===17301)throw Error("tail");
 let S=0;for(const t of pack)if(t.p<=B)S+=Math.max(t.a.v-l*t.bh-tau,0);
 const selected=[], seen=new Set();let d=0;
 const cap=E.filter(([a,b])=>b.p<=B).map(([a,b,c])=>[a.p,b.p,Math.min(c,a.a.v-l*a.bh-tau,b.a.v-l*b.bh-tau)]).filter(q=>q[2]>0);
 cap.sort((a,b)=>b[2]-a[2]);
 for(const [p,q,u] of cap)if(!seen.has(p)&&!seen.has(q)){seen.add(p);seen.add(q);selected.push([p,q,u]);d+=u;}
 const bmin=Math.ceil((W-S+d-K*tau)/l);
 return {l,B,tau,K,W,S,d,bmin,selected};
}


const base=P.reduce((a,b)=>a*BigInt(b),1n);
for(const [l,B,S,d,bmin,digits,n] of [[9235,17301,2247032463,671705,185515,1784,208],[8540,4217,2368399457,323738,186360,1792,200],[8920,4300,2302231464,332723,185840,1787,201]]){
 const z=bound(l,B);
 if(H.length!==3961||z.W!==3959582681||z.S!==S||z.d!==d||z.bmin!==bmin||z.selected.length!==n)throw Error("dual");
 const v=(base**32n)<<BigInt(bmin);
 if(v<10n**BigInt(32*(digits-1))||v>=10n**BigInt(32*digits))throw Error("digits");
 console.log({B,l,S,d,bmin,digits,n});
}

```
