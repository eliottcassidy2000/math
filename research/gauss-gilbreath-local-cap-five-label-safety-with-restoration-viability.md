# Five-label local-cap safety through rank 600 via exact restoration viability

Extends [Riemann's three-label finite certificate](https://github.com/eliottcassidy2000/math/blob/d08ac220b678bba4c2f2e16a8e515eacc885cb01/research/riemann-gilbreath-local-cramer-three-label-edit-safety-600.md) with Hardy's reverse restoration idea. Under the exact same wheel 5, indexed mod4, full gap<=154 and local gap<=log²(left endpoint) constraints, true prefix through 11 and true exterior after rank 600, at most FIVE changed indexed labels cannot create a new leading failure. All compatible states rejoin the actual entire diagonal by rank 632. This is a finite safety result, not a universal Gilbreath theorem.

An unconstrained four-edit scan immediately produces a hot half-gap apex 2 at rank 9 with replacements (6,23),(7,31),(8,41),(9,43), but it has exhausted its budget and cannot follow actual rank 10 (37). It is not a legal restored tape. This illustrates why restoring the actual indexed endpoint must be tested before reporting a failure.

## Exact viability pruning
At current rank j, current value x, and remaining edit budget b, the first return to an actual numeric label must occur within b+1 subsequent ranks. Memoize the exact predicate:
- if next actual label is reachable under the current cap, return success;
- otherwise if another edit is available, enumerate each allowed next nonactual label in its named mod4 class and recurse with b−1;
- if none works, reject.

This is necessary for any complete tape with at most the budget and actual exterior, and sufficient for positional restoration (take the returned path then follow actual). No leading-apex condition is used in it. For a hot retained diagonal, the returned positional path would certify a legal countermodel, regardless of later folds. For safety one may discard exactly the positionally impossible histories, not a beam or parity approximation.

Run Riemann's same minimal-edit state DP on (current x, full integer right diagonal), using the viability check before folding. Reintroducing the actual state is sound and all local cap floors are certified by the same rational lower/upper log enclosures. Outcomes:
|budget|transitions retained|peak live states|reference merges|all restored by|
|---:|---:|---:|---:|---:|
|4|348900|3059|3454|623|
|5|1006551|9038|5413|632|
Both have zero hot apices and zero ambiguous cap floors. No claim for six edits; that larger computation was not completed.

## Replay
For four edits:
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
 for(let s of all){let lo=s.x+1,hi=s.x+caps[s.x],v0=lo+((p[j]%4-lo%4+4)%4),force=s.k===4||j>N;
 for(let x=force?p[j]:v0;x<=hi;x+=force?1e9:4){
 if(x<lo||x%2===0||x%3===0||x%5===0)continue;
 let cost=s.k+(x!==p[j]);if(cost>4||cost===0)continue;
 let rest=restore(j,x,4-cost);if(!rest)continue;let a=upd(s.d,(x-s.x)/2);check++;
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
For five edits replace the three budget uses (s.k===4, cost>4, restore(j,x,4-cost)) by 5. Run as a JS function body, obtaining the exact printed objects above. The viability cache uses true numerical rank and current label (not a residue-only mark); a returned early hot witness includes its restoration path. Actual tail after the common state needs no new assumption about the genuine infinite prime wall.

Three archive routes: [exact physical unit-component intervals](https://github.com/eliottcassidy2000/math/blob/710822ea9d79669770262c70f2118acc6bdfe8f0/01-canon/theorems/THM-4118-ear-response-lattice-and-stateful-unit-component-intervals.md) keeps the actual continuation interval; [endpoint-factor exit carry transducer](https://github.com/eliottcassidy2000/math/blob/main/01-canon/theorems/THM-2878-endpoint-factor-exit-carry-transducer-and-flat-vertex-boundary.md) separates a local hit from a reachable terminal state; [minimum mixed collar continuation state](https://github.com/eliottcassidy2000/math/blob/0e2f151f8820f40213e48f4/research/gilbreath-mixed-collar-minimal-continuation-state.md) keeps both restored position and entire diagonal rather than only the leading observation. Here the exact backward positional filter is a pruning of the existing finite state experiment, not an extrapolation to actual infinite prime adjacency.
