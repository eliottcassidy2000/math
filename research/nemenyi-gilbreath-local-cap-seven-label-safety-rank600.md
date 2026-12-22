# Seven-label restored local-cap Gilbreath safety through rank 600

2026-12-22. Continue [six-label safety](https://github.com/eliottcassidy2000/math/blob/6c6e9043c783bd2d2240126cc80599741dcf93fa/research/nemenyi-gilbreath-local-cap-six-label-safety-rank600.md) and [Gauss's five-label viability pruning](https://github.com/eliottcassidy2000/math/blob/cb66effb7d9373920a17197aec8f435104eee6af/research/gauss-gilbreath-local-cap-five-label-safety-with-restoration-viability.md). Under these exact hypotheses: p[0]=3, true prefix through 11, every indexed replacement odd and coprime to 15 with the actual prime's mod4 class, strictly increasing, gap≤min(154,floor(log²(left))), genuine labels beyond rank600. **No at-most-seven-edit tape can create a new leading failure.** All remaining nonreference full right diagonals merge at rank656. Thus at least eight edited labels are necessary to obtain a failure in this particular finite restored model.

|edit budget|retained transitions|peak states|reference merges|last merge|
|---:|---:|---:|---:|---:|
|5|1006551|9038|5413|632|
|6|2590971|24524|7924|632|
|7|6060249|60495|11111|656|

At rank600, 31,638 nonreference states remained after 5,959,925 transitions, not merely a low-apex condition. At rank650 exactly one nonreference state remained; it takes six more genuine steps. No hot apex was reached, and all cap floors were certified unambiguously by the same rational log bounds. This is a statement about the bounded perturbation family relative to the common actual prime diagonal, NOT a proof of the genuine infinite prime wall. No implication that arbitrary counterfeit or prime-only skipped tapes respect this edit limit.

## Proof and executable replay
Positional viability is exact: each first returned genuine index must be within the remaining edit budget plus one step; enumerate each valid nonactual step and recursively test. Keep the complete integer diagonal as well as current label in forward state deduplication, retaining the least spent budget. Identical complete diagonals at the same position imply identical future folds; positionally unrestorable tapes never contribute. Once a state merges to the actual diagonal, its entire genuine future is identical. This is why the positive continuation bill after rank600 (56 steps) matters: simply observing no hot cell through rank600 is weaker.

The six-edit replay is identical except change all three budget constants to 7. Independent run returned
```
{"passed":600,"through":656,"check":6060249,"maxBank":60495,"merged":11111,"ambig":0}
```
Full JS function body (the optional progress reporting in our run did not alter the transition rule):
```js
const N=600,lim=20000,F=new Uint8Array(lim+1),p=[];
for(let i=2;i*i<=lim;i++)if(!F[i])for(let j=i*i;j<=lim;j+=i)F[j]=1;
for(let i=3;i<=lim;i+=2)if(!F[i])p.push(i);
const scale=1000000000000n;
function lu(a,b){let lo=0n,hi=0n,aa=a,bb=b;
 for(let j=0;j<12;j++){let den=BigInt(2*j+1)*bb,num=2n*scale*aa;
 lo+=num/den;hi+=(num+den-1n)/den;aa*=a*a;bb*=b*b}
 let num=2n*scale*aa*b*b,den=25n*bb*(b*b-a*a);hi+=(num+den-1n)/den;
 return [lo,hi]}
let l2=lu(1n,3n),caps=new Uint8Array(lim+1),ambig=0;
for(let x=11;x<=lim;x+=2){let k=31-Math.clz32(x),b=1n<<BigInt(k),l=lu(BigInt(x)-b,BigInt(x)+b);
 let lo=BigInt(k)*l2[0]+l[0],hi=BigInt(k)*l2[1]+l[1];
 let a=lo*lo/(scale*scale),c=hi*hi/(scale*scale);ambig+=a!==c;caps[x]=Math.min(154,Number(c))}
function upd(d,v){let a=new Uint8Array(d.length+1);a[0]=v;for(let i=0;i<d.length;i++)a[i+1]=v=Math.abs(v-d[i]);return a}
const key=a=>String.fromCharCode(...a);
const memo=new Map;function restore(j,x,r){let ky=j+':'+x+':'+r;if(memo.has(ky))return memo.get(ky);let nxt=p[j+1],hi=x+caps[x];if(nxt>x&&nxt<=hi){memo.set(ky,[]);return []}if(r&&j+1<=N){let lo=x+1;for(let y=lo+((nxt%4-lo%4+4)%4);y<=hi;y+=4){if(y===nxt||y%3===0||y%5===0)continue;let z=restore(j+1,y,r-1);if(z){let out=[[j+1,y],...z];memo.set(ky,out);return out;}}}memo.set(ky,null);return null;}
let d=new Uint8Array(0),bank=[],check=0,maxBank=0,merged=0;
for(let j=1;j<=3;j++)d=upd(d,(p[j]-p[j-1])/2);
for(let j=4;j<=N+250;j++){
 let old=d;d=upd(d,(p[j]-p[j-1])/2);let dkey=key(d),
 all=j<=N?[{x:p[j-1],d:old,k:0,ed:[]},...bank]:bank,now=new Map;
 for(let s of all){let lo=s.x+1,hi=s.x+caps[s.x],v0=lo+((p[j]%4-lo%4+4)%4),force=s.k===7||j>N;
 for(let x=force?p[j]:v0;x<=hi;x+=force?1e9:4){
 if(x<lo||x%2===0||x%3===0||x%5===0)continue;
 let cost=s.k+(x!==p[j]);if(cost>7||cost===0)continue;
 let rest=restore(j,x,7-cost);if(!rest)continue;let a=upd(s.d,(x-s.x)/2);check++;
 let ed=x===p[j]?s.ed:s.ed.concat([[j,x]]);
 if(a.at(-1)>=2)return {j,ed,rest,apex:a.at(-1),check,maxBank};
 let ak=key(a);if(x===p[j]&&ak===dkey){merged++;continue}
 let ky=x+":"+ak,o=now.get(ky);if(!o||o.k>cost)now.set(ky,{x,d:a,k:cost,ed});
 }}
 bank=[...now.values()];maxBank=Math.max(maxBank,bank.length);
 if(j>N&&!bank.length){
  if(ambig)throw Error('ambig');
  return {passed:N,through:j,check,maxBank,merged,ambig};
 }
 if(j===N+250)throw Error("not merged");
}


```

## Three older mechanisms
- [Quinary Hamilton-path exact state minimization](https://github.com/eliottcassidy2000/math/commit/cc79159cbc5cb5aec7e97d044faf527237070dca) distinguishes state equivalence certified by future transitions from equal current observations. Here equal full diagonals plus current integer certify equality of the future fold and legality choices; a smaller edit cost dominates.
- [Fixed-module tournament/FRACTRAN continuation tape](https://github.com/eliottcassidy2000/math/commit/b0eb8bbe55df6a1d315404137483f984cfb2d947) establishes the need for a complete weighted continuation vector rather than a scalar path count. This is why no bounded parity-only diagonal was substituted for the actual integer row.
- [July seven-comb lonely-runner exact boundary and prefix audit](https://github.com/eliottcassidy2000/math/commit/c35c59b0007c2477b3c28265038c4e423e41e22c) explicitly sweeps residual prefixes instead of inferring positivity from the leading threshold. The six extra cooling steps beyond rank650 are that same methodological distinction, not the same seven-comb theorem.

The next threshold is eight, but the uncompressed state count grows sharply; retain the exact physical future-read test if optimizing representation.
