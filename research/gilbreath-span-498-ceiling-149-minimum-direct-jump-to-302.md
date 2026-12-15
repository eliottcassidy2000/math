# Three simultaneous rewrites are necessary for a direct jump to offset 302

Fix the span-498 mod-seven blocker assignment at ceiling 149, in the same orientation as the [radius-five census](https://github.com/eliottcassidy2000/math/blob/fc7b9b6f4cf9e8297ce678b10c238c526bb659e4/research/gilbreath-span-498-ceiling-149-holes-radius-five.md). Let C be the [1,160-state one-hole component](https://github.com/eliottcassidy2000/math/blob/c2cd918a68debabba53573a02c86dc9c5a4ebf5b/research/gilbreath-span-498-ceiling-149-one-hole-component.md) of the published starting assignment. The minimum Hamming distance from C to an optimal assignment with hole at actual offset 302 is **exactly three**.

For the upper bound, first change `107:40, 89:58` by legal single rewrites (holes 80 → 116 → 158), then simultaneously change `47:32, 97:43, 113:10` (new hole 302). Residues are in half-offset convention. Serializing the final batch in order 113,47,97 gives holes {86,158}, {86,302}, {302}; two holes suffice. From the original start, the five rewrites are also shortest by the earlier radius census.

For the lower bound, the earlier component calculation excludes distances zero and one. For each of its assignments and each pair i,j of primes, retain every other residue. Any such retained residue covering half-offset 151 rules out that pair. Otherwise, delete 151 from the list of points that remain to be covered. Enumerate every safe changed residue for i avoiding 151. If anything is still uncovered after this residue, the new residue at j is forced by any one of those points, and can be tested against the whole residual set. If nothing remains, j can be assigned any safe changed residue avoiding 151. No pair passes. The replay recomputes the component by the private-site rule, so no list of its vertices is assumed.

This concerns a **direct** jump from the original one-hole component to a specified target, not arbitrary chains of two-coordinate jumps through other components, nor the existence of a consecutive-prime tent.

```js
const R=[[3,2],[5,2],[7,6],[11,4],[13,3],[17,12],[19,12],[23,6],[29,22],[31,11],[37,19],[41,33],[43,21],[47,10],[53,25],[59,49],[61,30],[67,28],[71,1],[73,32],[79,45],[83,2],[89,79],[97,26],[101,53],[103,60],[107,58],[109,99],[113,43],[127,48],[131,100],[137,106],[139,66],[149,61],[151,40]];
const O=[0,9,18,24,36,39,54,84,96,129,141,171,186,189,201,219,234,249];
function solve(R,O){
R=R.slice(0,-1); const U=Array.from({length:250},(_,i)=>i).filter(i=>!O.includes(i));
const full=(1n<<BigInt(U.length))-1n; const bit=x=>1n<<BigInt(U.indexOf(x));const tgt=bit(151);
const M=R.map(([p])=>Array.from({length:p},(_,a)=>O.some(x=>x%p===a)?null:U.reduce((m,x,i)=>m|(x%p===a?1n<<BigInt(i):0n),0n)));
const B=M.map((S,j)=>S.map((x,a)=>x===null||x&tgt?null:x));
const start=String.fromCharCode(...R.map(([,a])=>a)), q=[start], ds=new Map([[start,[null,0]]]);
const decode=s=>Array.from(s,x=>x.charCodeAt(0)), change=(s,j,a)=>s.slice(0,j)+String.fromCharCode(a)+s.slice(j+1);
const cuts=a=>{const v=a.map((x,j)=>M[j][x]);const P=[0n],S=Array(v.length+1).fill(0n);for(let j=0;j<v.length;j++)P.push(P[j]|v[j]);for(let j=v.length-1;j>=0;j--)S[j]=S[j+1]|v[j];return [v,P,S]};
const one=x=>x && !(x&(x-1n));
const trace=s=>{let t=[];for(let a=s;ds.get(a)[0]!==null;a=ds.get(a)[0]){const b=ds.get(a)[0];const j=[...a].findIndex((c,j)=>c!==b[j]);t.push([R[j][0],a.charCodeAt(j)]);}return t.reverse()};
for(const s of q){
const a=decode(s),[v,P,S]=cuts(a);const h=full^P.at(-1); const x=U[h.toString(2).length-1];
for(let j=0;j<v.length;j++){const priv=v[j]&~(P[j]|S[j+1]); const opts=priv===0n?M[j].flatMap((m,b)=>m!==null&&b!==a[j]&&!(m&h)?[b]:[]):one(priv)&&M[j][x%R[j][0]]!==null?[x%R[j][0]]:[];
for(const b of opts){const t=change(s,j,b); if(!ds.has(t)){ds.set(t,[s,ds.get(s)[1]+1]);q.push(t)}}
}}
let best=null,n=0; for(const s of q){const a=decode(s),[v,P,S]=cuts(a), targetOwners=v.flatMap((m,i)=>m&tgt?[i]:[]); if(targetOwners.length>2)continue;
for(let i=0;i<v.length;i++){let mid=0n;for(let j=i+1;j<v.length;j++){const resid=(full^(P[i]|mid|S[j+1]))&~tgt;mid|=v[j];if(targetOwners.some(k=>k!==i&&k!==j))continue;
for(let b=0;b<B[i].length;b++){const m=B[i][b];if(m===null||b===a[i])continue;const rest=resid&~m;if(!rest){const c=B[j].findIndex((x,k)=>x!==null&&k!==a[j]);if(c<0)continue;n++;if(!best)best=[trace(s),[R[i][0],b],[R[j][0],c]];continue;}
const y=U[rest.toString(2).length-1],c=y%R[j][0],z=B[j][c];if(z!==null&&c!==a[j]&&!(rest&~z)){n++;if(!best)best=[trace(s),[R[i][0],b],[R[j][0],c]];}
}}}}
return {n,best,component:q.length};
}
const a=solve(R,O);
if(a.component!==1160 || a.n!==0) throw Error(JSON.stringify(a));
const S=R.slice(0,-1).map(x=>x.slice());
const expected=[[116],[158],[86,158],[86,302],[302]], seen=[];
for(const [p,r] of [[107,40],[89,58],[113,10],[47,32],[97,43]]){
 S.find(x=>x[0]===p)[1]=r;
 if(O.some(x=>S.some(([p,a])=>x%p===a)))throw Error("marked hit");
 seen.push(Array.from({length:250},(_,i)=>i).filter(x=>!O.includes(x)&&S.every(([p,a])=>x%p!==a)).map(x=>2*x));
}
if(JSON.stringify(expected)!==JSON.stringify(seen))throw Error(JSON.stringify(seen));
```
