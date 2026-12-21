# The unsafe terminal quotient stops being injective at ten appends

Continue [Heraclitus's nine-gap inverse-fiber count](https://github.com/eliottcassidy2000/math/blob/7d6b362a98919e444bbba9c42d543fe342dd7551/research/heraclitus-gilbreath-nine-gap-terminal-quotient-bad-fibers-injective.md) at prime 199. The 37 failing nine-gap states were all singletons. At ten gaps and actual total cap 32 there are **482 unsafe input tapes in 404 terminal states**, out of 3,728,936 attainable terminal states. At exact span 32 there are 317 bad input tapes. The first bad bottom may occur at ranks 3,5,6,8,9,10, respectively on 18,400,7,2,47,8 tapes.

A collision already occurs among
```
(2,1,1,1,19,1,1,1,1,1)  [span 29]
(2,1,1,1,19,1,1,1,1,3)  [span 31]
(2,1,1,1,19,1,1,1,3,1)  [span 31]
```
All three have the same left apex vector, so no old driver sequence can distinguish them by any of the ten exits. The two span-31 tapes show that pinning the sum does not generally separate the fiber. The numbers of bad tapes at spans 28 through 32 are 1,9,38,117,317. There is no common endpoint across all unsafe tapes. The [pinned tenth-only witness](https://github.com/eliottcassidy2000/math/blob/ccd665cee49865a5c3a6e1b5fb523bddb2c28a2f/research/euclid-gilbreath-prime199-nine-to-twelve-prime-only-first-hits.md) shows specifically why the former 207 guard fails at the actual span.

## Exact replay

For a capped simplex, retain just the minimum lift sum during the forward pass: a larger sum at the same state admits no extra prepends. The same marked sequence of folds acts on all representatives of a state. For each unsafe state, recover **all** lifts under the cap by enumerating the nonnegative signs of each inverse fold and requiring each raw first gap to be positive. This does not expand the good fibers.

```js
const answer=(()=>{
const k=10,S=32,edge=[1,1,0,3,0,1,0,0,0,1,0,1,0,1,1,1,1,0,0,1,0,0,1,1,1,0,1,0,0,0,1,0,0,0,0,0,0,1,0,1,0,1,0,1],min=new Map();
function tai(c){let a=Uint8Array.from(c,x=>x.charCodeAt(0));for(let b of edge)for(let j=0;j<k;j++){b=Math.abs(a[j]-b);a[j]=b;}return a.findIndex(x=>x>1)+1;}
function ways(c,s){if(!c.length)return s===0?[[]]:[];const x=c.charCodeAt(0);if(x===0||x+c.length-1>s)return [];let a=[];
 function prev(i,u){if(i+1===c.length){for(const v of ways(u,s-x))a.push([x,...v]);return;}const l=c.charCodeAt(i),r=c.charCodeAt(i+1);prev(i+1,u+String.fromCharCode(l+r));if(r&&l>=r)prev(i+1,u+String.fromCharCode(l-r));}prev(0,"");return a;}
let cur=new Map([["",0]]),sizes=[];
for(let i=1;i<=k;i++){let next=new Map(),cap=S-k+i;for(let [c,s] of cur)for(let x=1;x+s<=cap;x++){
 let y=x,t=String.fromCharCode(x);for(let j=0;j<c.length;j++){y=Math.abs(y-c.charCodeAt(j));t+=String.fromCharCode(y);}
 if(!next.has(t)||x+s<next.get(t))next.set(t,x+s);
}cur=next;sizes.push(cur.size);}
let fail=new Map();for(let [c,s] of cur){let j=tai(c);if(j)fail.set(c,[s,j]);}
let bad=[],freq={}, byFirst={}, coll=[];
for(let [c,[s,j]] of fail){let set=[];for(let b=s;b<=S;b++)for(let v of ways(c,b)){bad.push(v);set.push(v);freq[b]=(freq[b]||0)+1;byFirst[j]=(byFirst[j]||0)+1;}if(set.length>1)coll.push(set);}
let endpoint=v=>{let b=199;return v.map(x=>b+=2*x);};let common=endpoint(bad[0]).filter(z=>bad.every(v=>endpoint(v).includes(z)));let not207=bad.find(v=>!endpoint(v).includes(207));
return {sizes,bad:bad.length,fail:fail.size,freq,byFirst,common,not207,coll:coll.slice(0,2)};
})();
console.log(answer);
if(answer.bad!==482||answer.fail!==404||answer.sizes.at(-1)!==3728936||String(Object.values(answer.freq))!=="1,9,38,117,317"||String(Object.values(answer.byFirst))!=="18,400,7,2,47,8"||answer.common.length)throw Error("count");
```
