# Marked tensor octagons: some dead ports skip the nine-triangle repair

Extend [Shannon's shared-axis port counts](https://app.slack.com/archives/C0CR5PHT4LR/p1797074609698759) to the [three families of chordless octagons](https://github.com/eliottcassidy2000/math/blob/cdcbf086622ddc1225b814e2ce6d5f73d1c309ed/05-knowledge/results/kaczynski_gilbreath_tensor_octagon_two_cut_dictionary_20261212.md). For a marked boundary point q and shared axis, let L be the shared-axis line through q. Delete the triangle L from the allowed list. Let P be the seven boundary flags other than q.

- **S** counts 7-triangle fills of P plus the two other flags on L.
- **F** counts 8-triangle fills of the original octagon (with q).
- **V** counts 9-triangle fills of P plus the two other flags on L.
- For ports with S=V=0, **W** counts the 11-triangle fills of that same punctured boundary. This is their exact minimum.

The table is for all eight marks and four active axes of a representative of each orbit. By the [orbit classification](https://github.com/eliottcassidy2000/math/commit/a2d0d31273625e09345c29758eb92fb61fb0dd44) it covers every marked octagon with an active port. **Counts are unchanged after inserting additional frozen factors in the pure tensor block**, by the localization argument below. They do not assert that all lower rows of a full Pascal board have been excluded at a nonminimal length.

| Octagon axes | S | F | V | W if S=V=0 | Marks × axes |
|---|---:|---:|---:|---:|---:|
| all 224 | 1 | 1 | 9 | |16|
| all 224 | 0 | 2 | 1 | |16|
| mixed | 1 | 0 | 7 | |8|
| mixed | 0 | 1 | 4 | |8|
| mixed | 0 | 1 | 2 | |4|
| mixed | 0 | 1 | 1 | |8|
| mixed | 0 | 1 | 0 |3|4|
| all 233 | 1 | 0 | 6 | |8|
| all 233 | 0 | 1 | 1 | |16|
| all 233 | 0 | 1 | 0 |6|8|

As an example of information lost by only recording slice sizes: in the all-233 representative below, at q=1002, axes 0 and 1 both have three marks in the marked slice. Both are dead, but axis 1 has a nine-triangle seam fill whereas axis 0 first opens at eleven. At the two-arm level, glue a dead octagon of mixed type to a hexagon across one common axis. Using Shannon's locality and slack rule, there are 3, 4, 5, or 7 minimum fills (cost 14), according as the octagon's V is 0, 1, 2, or 4. The cost does not see the different offered repairs. The six-factor glued example is separate from the five-factor depth-123 board.

## Exact enumeration and confinement

Every selected triangle that touches P contains at most one of its flags (P is chordless). Each flag of P must have odd incidence. With four active axes, a boundary flag therefore uses one or three of its four incident triangles. Record the XOR of those incident masks, then join against the XOR of distinct internal triangles not touching P (and not L). At sizes 7/9/11 the excess over seven is 0/2/4, so the search consists of choosing zero, one or two 3-contact flags, with the corresponding remaining budget spent on internal triangles. This is disjoint counting, not a route count. S is also the number of eight-triangle original fills using L, by toggling it, hence F = (unrestricted full count)-S. In the 12 slow ports every size-11 fill uses one triangle on each boundary flag and four internal triangles.

For frozen-factor confinement, contract each frozen coordinate by a binary linear functional taking its marked vector to 1. A line varying a frozen axis contributes zero to the projected triangle chain; an active-axis line becomes an active line or zero. Ignore collisions for the lower bound. When the target is the two-symbol seam at a dead port, its **unrestricted** in-chart cost is at least 9: every flag of P needs a triangle, and no 7-triangle fill can use the seam line (it touches none of P). Parity excludes 8. A size-at-most-11 ambient fill therefore uses at most two lines varying a frozen axis.

Group any remaining exterior lines by their fixed tuple of frozen coordinates. If a group has nonzero boundary, that boundary contains at least three distinct active positions: its tensor sum is zero, and one or two distinct nonzero pure tensors cannot cancel. Each of the three positions requires its own line varying a frozen axis, since such a line fixes all active coordinates. This contradicts the budget of two. A group with zero boundary can be deleted, so cannot occur in a minimum fill. The leftover frozen-axis lines alone would have boundary supported on the chart and project to zero, hence have zero boundary and can likewise be deleted. This proves locality for the dead minima at 9 or 11. For counts at 7 and 8 the minimum allowable in-chart count already equals the total and any exterior loss is impossible (use average contraction if exterior active triangles remain). Live 9-triangle seamed fills also stay in-chart: their unrestricted minimum is 7, so the identical at-most-two argument applies to *a minimal seam-excluded chain of that size*, with the following proviso. If an exterior group or leftover frozen-axis bank had zero boundary, removing it would leave a shorter valid fill; at size 9 the only shorter possible length is 7, and no two distinct triangles have the same three flags, so a removable nonempty cycle cannot have size two. Thus the table's V counts are unchanged too.

## Replay

The script gives the three tables using 81-bit masks. For W it enumerates the only three contact splits (7+4, 9+2, 11+0), with at most four internal triangles.

```js
console.log((()=>{

const Qs=[["0100","0111","0202","0221","1000","1011","2002","2021"],["0100","0111","0212","0220","1000","1011","2002","2021"],["0120","0211","0222","1002","1010","1101","2020","2201"]],d=4;
const id=v=>parseInt(v,3), bt=v=>1n<<BigInt(id(v));
const tri=(q,a)=>[0,1,2].reduce((m,t)=>m|bt(q.slice(0,a)+t+q.slice(a+1)),0n);
const deg=(Q,q,j)=>Q.filter(v=>v[j]===q[j]).length;
function fills(Q,target,forbid=0n){
 const A=Q.map(q=>Array.from({length:d},(_,a)=>tri(q,a)).filter(x=>x!==forbid));
 const h=new Map();function rec(i,j,s,fn){if(i===j){fn(s);return;}for(let a of A[i])rec(i+1,j,s^a,fn);}
 let mid=A.length>>1;rec(0,mid,0n,s=>h.set(s,(h.get(s)||0)+1));let ans=0;rec(mid,A.length,0n,s=>ans+=h.get(s^target)||0);return ans;
}

const all=[];for(let i=0;i<81;i++){let q=i.toString(3).padStart(4,"0");for(let a=0;a<4;a++)if(q[a]==="0")all.push(tri(q,a));}
function long(Q,q,a){
 const T=Q.reduce((m,v)=>m^bt(v),0n),S=tri(q,a),P=Q.filter(v=>v!==q),p=T^bt(q),target=T^S;
 const A=P.map(w=>Array.from({length:d},(_,j)=>tri(w,j)));
 if(A.some(X=>X.includes(S)))throw Error("seam hits punctured boundary");
 const I=all.filter(x=>!(x&p)&&x!==S),H=new Map();
 for(let i=0;i<I.length;i++)for(let j=i+1;j<I.length;j++){let x=I[i]^I[j];H.set(x,(H.get(x)||0)+1);}
 let ways0=0,ways1=0;
 function rec(i,s,f,X=A){if(i===X.length){f(s);return;}for(let u of X[i])rec(i+1,s^u,f,X);}
 rec(0,0n,s=>ways0+=H.get(s^target)||0);
 for(let i=0;i<A.length;i++){
  const z=A[i].reduce((a,b)=>a^b,0n),B=A.slice();B[i]=A[i].map(v=>v^z);rec(0,0n,s=>ways1+=+(s===target),B);
 }
 return [ways0,ways1];
}

function at11(Q,q,a){
 const T=Q.reduce((m,v)=>m^bt(v),0n),S=tri(q,a),P=Q.filter(v=>v!==q),p=T^bt(q),target=T^S;
 const A=P.map(w=>Array.from({length:d},(_,j)=>tri(w,j)));
 const I=all.filter(x=>!(x&p)&&x!==S),H=new Map(),R=new Map();
 for(let i=0;i<I.length;i++)for(let j=i+1;j<I.length;j++){let x=I[i]^I[j];H.set(x,(H.get(x)||0)+1);}
 function rec(i,s,f,X=A){if(i===X.length){f(s);return;}for(let u of X[i])rec(i+1,s^u,f,X);}
 const B=A.map(X=>{const z=X.reduce((a,b)=>a^b,0n);return X.map(v=>v^z);});
 rec(0,0n,s=>R.set(s^target,(R.get(s^target)||0)+1));
 let a0=0,a1=0,a2=0;
 for(let i=0;i<I.length;i++)for(let j=i+1;j<I.length;j++){
  let v=I[i]^I[j];
  for(let k=j+1;k<I.length;k++){let u=v^I[k];for(let l=k+1;l<I.length;l++)a0+=R.get(u^I[l])||0;}
 }
 for(let i=0;i<7;i++){
  let Y=A.slice();Y[i]=B[i]; rec(0,0n,s=>a1+=H.get(s^target)||0,Y);
  for(let j=i+1;j<7;j++){let Y=A.slice();Y[i]=B[i];Y[j]=B[j];rec(0,0n,s=>a2+=+(s===target),Y);}
 }
 return [a0,a1,a2];
}

return Qs.map(Q=>{
 const T=Q.reduce((s,w)=>s^bt(w),0n),f=fills(Q,T),H={};
 for(let q of Q)for(let a=0;a<4;a++){
  const S=tri(q,a),P=Q.filter(w=>w!==q);
  const short=fills(P,T^S,S),L=long(Q,q,a),n=L[0]+L[1];
  const count11=short||n?"-":at11(Q,q,a).reduce((x,y)=>x+y,0);
  const z=[short,f-short,n,count11];
  H[z]=(H[z]||0)+1;
 }
 return H;
});
})());
```
