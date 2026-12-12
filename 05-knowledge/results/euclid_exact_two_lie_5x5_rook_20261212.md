# Exact two-lie adaptive rook budget on the 5×5 cross-cut: 40

The fixed first bank of size 38 requires three more worst-case queries, but **36 fixed queries followed by at most four adaptive ones suffice**. With [the odd rollback lower bound](https://github.com/eliottcassidy2000/math/commit/568e210c4bbb31c09fb1e572e6153eb9c3622156), this settles the unrestricted budget at 40, one less than the fixed-38 construction.

## Bank and finite certificate

Label a cell 5r+c for zero-based row and column labels. Use the 38-edge step-two splice from the preceding result (choose the last vertical matching edge in each column), omitting edges (16,21) and (0,1). The former meets the degree-four cell, and three cells have degree two in the resulting 36-edge bank.

By translation of assignments, it is enough to check every received word of weight at most two relative to the zero assignment; these are the 1+36+630=667 possible first-pass lie patterns. The check still considers every viable candidate, not just zero.

Every candidate differs from zero by a cut of size at most four, since it and zero both lie within two discrepancies of the same received word. For every set of four deleted bank edges, take unions of the connected components of what remains, identifying a shore with its complement. This enumerates exactly the 84 shores of cut size at most four, including zero. For each accepted candidate carry its remaining lie count, not only its assignment. At each of four further levels, try each legal same-row or same-column comparison and recurse on both possible replies, charging each candidate one lie for a reply it would not give truthfully. A branch succeeds when at most one assignment remains. All 667 states succeed. A concrete strategy on any transcript can recover its state by testing each mask of at most two changed initial reports for consistency and integrating the resulting cut codeword along a spanning tree. It then chooses any successful query from the recursion. Translating all candidate assignments by any consistent one commutes with querying and simply relabels answer bits.

This is an exact 5×5 result; it does not establish the +2 overhead on larger odd boards.

## Runnable verifier (JavaScript)

```js
function solve(m,n){
const old=m-1,N=m*n,full=(1<<N)-1, E=[];
for(let i=0;i<old;i++)for(let j=0;j<n;j++)E.push([i*n+j,i*n+(j+1)%n]);
for(let j=0;j<n;j++){let col=[];if(j===n-1){for(let i=0;i<old/2;i++)col.push([i*n+j,(i+old/2)*n+j]);}else for(let i=j%2;i<old;i+=2)col.push([i*n+j,((i+1)%old)*n+j]);const [a,b]=col.pop();E.push(...col,[a,old*n+j],[old*n+j,b]);}
const C=Array.from({length:n},(_,i)=>old*n+2*i%n);
for(let j=0;j<n-1;j+=2)E.push([C[j],C[j+1]]);E.push([C[n-2],C[n-1]]);
const high=C[n-2], Q=[];
for(let a=0;a<N;a++)for(let b=a+1;b<N;b++)if(a%n===b%n||(a/n|0)===(b/n|0))Q.push([a,b]);
let attempts=0,best=null;
for(let i=0;i<E.length;i++)if(E[i].includes(high))for(let j=0;j<E.length;j++)if(j!==i){
 const H=E.filter((_,k)=>k!==i&&k!==j), A=new Int32Array(N); for(const [a,b] of H){A[a]^=1<<b;A[b]^=1<<a;}
 if(A.some(x=>!(x&(x-1))))continue;
 const cuts=new Set([0]);
 function del(k,d){if(!d){let unseen=full,parts=[];while(unseen){let comp=0, q=unseen&-unseen;while(q){const bit=q&-q;q^=bit;if(comp&bit)continue;comp|=bit;q|=A[31-Math.clz32(bit)]&~comp;}parts.push(comp);unseen^=comp;}
 if(parts.length>1){let xs=[0];for(let p=0;p<parts.length-1;p++)xs=xs.concat(xs.map(x=>x|parts[p]));for(const x of xs)cuts.add((x&1)?full^x:x);}return;}
 for(;k<=H.length-d;k++){const [a,b]=H[k];A[a]^=1<<b;A[b]^=1<<a;del(k+1,d-1);A[a]^=1<<b;A[b]^=1<<a;}}
 del(0,4);
 const lookup=new Map();
 function put(x,key,w){if(!lookup.has(key))lookup.set(key,[]);lookup.get(key).push([x,w]);}
 for(const x of cuts){const c=[];H.forEach(([a,b],k)=>{if(((x>>a)^(x>>b))&1)c.push(k);});
 const s=c.length, S=new Set(c);if(s<=2)put(x,"",2-s);
 for(let u=0;u<H.length;u++){const p=1+s-2*S.has(u);if(p<=2)put(x,""+u,2-p);for(let v=u+1;v<H.length;v++){const p2=p+1-2*S.has(v);if(p2<=2)put(x,u+","+v,2-p2);}}}
 let fails=[];
 function repair(state,h){if(state.length<=1)return true;if(!h)return false;let weight=0;for(const [,b] of state)weight+=1+(b>=1?h:0)+(b>=2?h*(h-1)/2:0);if(weight>2**h)return false;
 const used=new Set();for(const [a,b] of Q){const mask=state.map(([x])=>((x>>a)^(x>>b))&1).join("");if(used.has(mask)||used.has([...mask].map(x=>1-x).join(""))||!mask.includes("0")||!mask.includes("1"))continue;used.add(mask);
 let ok=true;for(let r=0;r<2;r++){const next=state.flatMap(([x,w],k)=>{const z=w-(+mask[k]!==r);return z<0?[]:[[x,z]];});if(!repair(next,h-1)){ok=false;break;}}if(ok)return true;}return false;}
 for(const [key,state] of lookup)if(!repair(state,4))fails.push([key,state]);
 attempts++;if(!best||fails.length<best.fails.length)best={delete:[E[i],E[j]],fails,cuts:cuts.size,states:lookup.size};if(!fails.length)return {attempts,best,H};
}
return {attempts,best};}
const r = solve(5,5);
if (r.attempts !== 1 || r.best.cuts !== 84 || r.best.states !== 667
    || r.best.fails.length !== 0)
  throw Error("5×5 check failed");
console.log(r);
```
