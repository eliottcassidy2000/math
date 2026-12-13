# Gap cap twelve: height three disappears at cut 51

**Theorem.** For any block of consecutive primes all above 19 whose gaps are at most 12, the normalized array starting with g=(gap/2)−1 is capped by **2 from cut 51 onwards**, wherever those rows exist. At cut 50 a height-three apex is still possible under every prime-wheel admissibility test. Thus the upper bound is sharp for ordinary congruence sieving, and conditionally sharp for actual consecutive primes under Dickson. Height 2 at this cap, and the unrestricted Gilbreath conjecture, are not settled.

This continues [Shannon’s cut-28 height-four drop](https://github.com/eliottcassidy2000/math/commit/d5072aa2c1f2974c65b5a160aa416be0b171bfd7). Inspection of shallow {0,3} strips by itself does not prove the next drop, because their earlier cones can contain height 4. The extra mark that makes a finite search possible is **one marked 4 in a strip of 1s and 4s**.

## Go backwards to the first two-valued strip

Use the familiar max-ancestor lemma: a height-H apex in a cone capped by H has no interior-height leaf. By induction one parent is H and so that entire overlapping half-cone consists of extrema. When the other parent (zero) is curried against the last remaining leaf, the intermediary outside heights belong to {0,H}. Both maps x↦x and x↦H−x preserve (0,H); hence that last leaf was extreme. On a {0,H} cone, the test is then the ordinary Lucas XOR.

Shannon’s bound gives cap 4 from cut 3 and cap 3 from cut 28. Suppose a cone still has apex 3 at cut T≥28. Its row-28 base is pure {0,3} by the lemma. Go back to the *first* row q between 3 and 28 whose slice of this same cone is pure {0,3}.

- If q=3, the exact wheel strip graph on the wheel through 11 has longest {0,3} strip length 38. Therefore T≤3+38−1=40 in this case.
- Otherwise put r=q−1. Every difference of neighboring row-r values is divisible by 3, hence the entire row-r slice has **one common residue mod 3**. Residue 0 contradicts minimality of q; residue 2 is constant 2 in the cap-4 regime and gives eventual zero. Thus row r belongs to {1,4}, and it must contain at least one 4 or the apex is zero. A length-w strip at row r can only support T≤r+w−1.

The proof pattern is independent of prime gaps: when moving from cap H to apex H−1, H≥3, the first new pure strip {0,H−1} pulls one row back to a pure strip of the single shifted type {1,H}, or to a constant row that cannot support a nonzero apex. The restriction here is knowing the prior cap H at all relevant earlier slices. It does not replace the wheel computation.

## Certify every marked shifted strip, without enumerating its whole top cone

For fixed r in 3,…,27, a marked 4 at row r has a row-3 base of r−2 cells in {0,4} with odd Lucas read. Enumerate exactly those seeds using the wheel-through-11 graph retaining three consecutive original normalized gaps and the rightmost prime residue. To append a raw gap, append a new vertex at distance 2(c+1) and retain the actual fourth-gap absolute-difference output at cut 3; all three previous gaps and the sign choices are tied to the same residue phase. Add primes 13 and 17 as extra CRT phases through P=221. When needed also add 19 through P=4199.

Condition on the *entire marked seed* and its phase in both wheels. The left and right extensions are now independent. For a right extension retain the last r top gaps and the rightmost residues; append any legal gap and accept exactly when the resulting adjacent cut-r value is 1 or 4. Reverse the seed and negate the left starting residues to use the same calculation on the left. Memoized longest-path values give the two exact extension lengths; together with the marked 4 their sum gives the longest shifted strip at that seed. Taking maxima over all seeds is exact. The replay detects a cycle rather than returning a finite upper bound if an extension graph is cyclic. No such failure occurs in the needed branches.

The maximum strip lengths for r=3,…,27 through prime 17 are:
```text
39,35,26,37,37,47,17,38,34,38,26,38,34,26,14,22,34,18,9,11,13,6,4,24,9
```
Only r=8,14,19 can reach T=51 with these lengths. Adding 19 reduces their exact maxima to 43,31,29, respectively, which give T≤50,44,47. The first-pure-row alternative above also ends no later than 40. This proves cut 51; no still-larger height can reappear.

## All-wheel sharpness at cut 50

Use the normalized tape
```text
212343450434523455250525221234345043212505101250104
```
It has 51 gaps, 52 offsets, span 382, and direct integer apex 3 at cut 50. Starting from its leftmost height 4 at row 8, the corresponding shifted strip has length 43. Its numbers of occupied classes at primes (2,3,5,7,11,13,17,19,23,29,31,37,41,43,47) are (1,2,4,6,10,12,16,18,21,27,29,32,34,36,37). All are strict, and every remaining prime exceeds the number of offsets. The reversal also witnesses sharpness. As in the [earlier CRT lift](https://github.com/eliottcassidy2000/math/blob/7842a565ef56f5aab433375306cc175cd14ad73c/research/gilbreath_four_zero_chart_mod3_or_gate_20261213.md#3-sharpness-against-fixed-local-congruences-conditional-on-prime-tuples), force skipped offsets composite with distinct auxiliary primes larger than the span, then apply Dickson to the designated forms in that progression. The witness is not asserted to occur in actual primes without that conjecture.

The next height, 2, is not certified by the same single shift. Once the earlier cap is 4, the parity-constant precursor can be {0,2,4} or {1,3}; at the later cap 3 those reduce to two-level options, but the time of the transition matters. The current result gives a clean cap-two row at 51 from which to start the parity-period approach.

## Reproduce

Run this JavaScript with Node. Every finite extension calculation uses the exact original gaps. The wheel is split into coprime pieces solely to avoid constructing the Cartesian product in advance. The checks include the direct integer and prime-admissibility replay of the witness.

```js
function graph(Q,D,k,cap=5){const gcd=(a,b)=>b?gcd(b,a%b):a;const ok=Array.from({length:Q},(_,i)=>gcd(i,Q)===1);const G=new Map;function add(r,w){if(w.length===k){G.set([r,...w].join(","),[]);return;}for(let a=0;a<=cap;a++){const s=(r+2*(a+1))%Q;if(ok[s])add(s,[...w,a]);}}for(let r=0;r<Q;r++)if(ok[r])add(r,[]);
function apex(w){for(;w.length>1;)w=w.slice(1).map((v,i)=>Math.abs(v-w[i]));return w[0]}
for(const [id,e] of G){const [r,...w]=id.split(",").map(Number);for(let a=0;a<=cap;a++){const s=(r+2*(a+1))%Q;if(!ok[s])continue;const h=apex([...w,a]);if(h===0||h===D)e.push([[s,...w.slice(1),a].join(","),a,h]);}}
return G}
function SCC(G){const idx=new Map, low=new Map, stack=[], seen=new Set, out=[];function go(v){low.set(v,idx.size);idx.set(v,idx.size);stack.push(v);seen.add(v);
 for(const [w] of G.get(v)){if(!idx.has(w)){go(w);low.set(v,Math.min(low.get(v),low.get(w)));}else if(seen.has(w))low.set(v,Math.min(low.get(v),idx.get(w)));}
 if(low.get(v)===idx.get(v)){const C=[];let w;do{w=stack.pop();seen.delete(w);C.push(w);}while(w!==v);out.push(C);}}
for(const v of G.keys())if(!idx.has(v))go(v);return out;}
function result(Q,D,k){const G=graph(Q,D,k);const cs=SCC(G);let hot=0, cyc=0, size=0,longest=0;for(const c of cs){const v=new Set(c),e=c.flatMap(x=>G.get(x).filter(([w])=>v.has(w)));if(e.length){cyc++;size=Math.max(size,c.length);if(e.some(z=>z[2]))hot++}}
if(!cyc){const L=new Map;for(const [v] of cs) L.set(v,Math.max(0,...G.get(v).map(([u])=>1+L.get(u))));longest=Math.max(...L.values());}
return [Q,D,k,G.size,cyc,hot,size,longest];}
function marked(Q, r, P, LIMIT=1e6) {
 const g=graph(Q,4,3), C=SCC(g); const L=new Map; for(const c of C){if(c.length>1||g.get(c[0]).some(e=>e[0]===c[0]))throw 'seed cycle';const [v]=c;L.set(v,Math.max(0,...g.get(v).map(([w])=>1+L.get(w))));}
 const m=r-2, maxL=Math.max(...L.values()); if(m>maxL)return {Q,r,m,marks:0};
 const gcd=(a,b)=>b?gcd(b,a%b):a,on=Array.from({length:Q},(_,i)=>gcd(i,Q)===1);
 const pU=Array.from({length:P},(_,i)=>gcd(i,P)===1); const table=new Map;function A(s){let found=table.get(s);if(found!==undefined)return found;let a=[...s].map(Number);while(a.length>1)a=a.slice(1).map((v,i)=>Math.abs(v-a[i]));table.set(s,a[0]);return a[0];}
 const memo=new Map;
 function extend(u,vp,s){const key=u+','+vp+','+s;if(memo.has(key)){const v=memo.get(key);if(v===-1)throw 'extend cycle';return v;}
 if(memo.size>=LIMIT)throw 'size cap';memo.set(key,-1);let best=0,choice=-1;
 for(let c=0;c<=5;c++){const v=(u+2*(c+1))%Q;const pz=(vp+2*(c+1))%P;if(!on[v]||!pU[pz])continue;const a=A(s+c);if(a!==1&&a!==4)continue;
 const n=1+extend(v,pz,s.slice(1)+c);if(n>best){best=n;choice=c;}}
 memo.set(key,best);return best;}
 let marks=0,max=0,witness=null;const cnt={};function visit(v,j,bit,s,x0){if(j===m){if(!bit)return;const u=Number(v.split(',')[0]), off=[0];for(const d of s)off.push(off.at(-1)+2*(1+Number(d))); const last=off.at(-1);
 for(let p0=0;p0<P;p0++){if(off.some(x=>!pU[(x+p0)%P]))continue;marks++;const a=extend(u,(p0+last)%P,s.slice(1)),b=extend((Q-x0)%Q,(P-p0)%P,[...s].reverse().join('').slice(1));cnt[1+a+b]=(cnt[1+a+b]??0)+1;
 if(1+a+b>max){max=1+a+b;witness={s,x0,u,p0,a,b};}}return;}
 for(const [w,c,k] of g.get(v))if(L.get(w)>=m-j-1)visit(w,j+1,bit^+(k!==0&&((j&(m-1))===j)),s+c,x0);}
 try{for(const [v,l] of L){if(l<m)continue;const [u,...s]=v.split(',').map(Number);const x0=(u+Q-s.reduce((x,y)=>x+2*(y+1),0))%Q;visit(v,0,0,s.join(''),x0);}}catch(e){return {Q,r,m,marks,max,witness,memo:memo.size,error:String(e)}}return {Q,r,m,marks,max,witness,memo:memo.size};}

const want=[39,35,26,37,37,47,17,38,34,38,26,38,34,26,14,22,34,18,9,11,13,6,4,24,9];
if(result(2310,3,3).join(",")!=="2310,3,3,5537,0,0,0,38")throw Error("pure");
for(const [i,w] of want.entries()) {
 const x=marked(2310,i+3,221);if(x.error||x.max!==w)throw Error(JSON.stringify(x));
}
for(const [r,w] of [[8,43],[14,31],[19,29]]) {
 const x=marked(2310,r,4199);if(x.error||x.max!==w)throw Error(JSON.stringify(x));
}
let row=[..."212343450434523455250525221234345043212505101250104"].map(Number), off=[0];
for(const x of row)off.push(off.at(-1)+2*(x+1));
if(off.length!==52||off.at(-1)!==382)throw Error("span");
for(const p of [2,3,5,7,11,13,17,19,23,29,31,37,41,43,47])
 if(new Set(off.map(x=>x%p)).size===p)throw Error("wheel");
let cut=0;
while(row.length>1){
 if(cut===8&&(row[0]!==4||row.some(x=>x!==1&&x!==4)))throw Error("marked row");
 row=row.slice(1).map((v,i)=>Math.abs(v-row[i]));cut++;
}
if(row[0]!==3||cut!==50)throw Error("apex");
console.log("cap-12 third drop and all-wheel sharp witness verified");
```

## The 19 clock is indispensable for this third drop

Through 17, the crude length budget permits cut 54, but the exact Lucas test eliminates both cut 54 and cut 53. Thus **cap 2 at cut 53** already holds above 17. At cut 52, exactly eight normalized gap words pass the 17-wheel and have apex 3, in four reversal pairs, all arising from a shifted strip at row 19. All eight words cover all classes mod 19 and miss a class at every other prime. In particular no collection of replacement prime-wheel exclusions that omits 19 can certify the cut-51 result. This is a different indispensable-prime statement from [Gauss's bank for the second drop](https://github.com/eliottcassidy2000/math/commit/afe2730fb4ade0561a2739b6437fc2162fab3658). It does not claim that all the other primes in the third-drop bank are individually necessary.

To reproduce, append the following to the replay. Require the marked 4 to be Lucas-selected (an odd apex always has such a mark). Glue actual left/right paths only when their combined parity offsets leave the marked contribution odd. Deduplicate by normalized top word, not by residue phase or by which 4 was marked. The 52-cut candidate test deliberately omits 19 until the final guard census.

```js
function target(Q, r, P, T, LIMIT=1e6) {
 const g=graph(Q,4,3), C=SCC(g); const L=new Map; for(const c of C){if(c.length>1||g.get(c[0]).some(e=>e[0]===c[0]))throw 'seed cycle';const [v]=c;L.set(v,Math.max(0,...g.get(v).map(([w])=>1+L.get(w))));}
 const m=r-2, maxL=Math.max(...L.values()); if(m>maxL)return {Q,r,m,marks:0};
 const gcd=(a,b)=>b?gcd(b,a%b):a,on=Array.from({length:Q},(_,i)=>gcd(i,Q)===1);
 const pU=Array.from({length:P},(_,i)=>gcd(i,P)===1); const table=new Map;function A(s){let found=table.get(s);if(found!==undefined)return found;let a=[...s].map(Number);while(a.length>1)a=a.slice(1).map((v,i)=>Math.abs(v-a[i]));table.set(s,a[0]);return a[0];}
 const memo=new Map;
 function extend(u,vp,s){const key=u+','+vp+','+s;if(memo.has(key)){const v=memo.get(key);if(v===-1)throw 'extend cycle';return v;}
 if(memo.size>=LIMIT)throw 'size cap';memo.set(key,-1);let best=0,choice=-1;
 for(let c=0;c<=5;c++){const v=(u+2*(c+1))%Q;const pz=(vp+2*(c+1))%P;if(!on[v]||!pU[pz])continue;const a=A(s+c);if(a!==1&&a!==4)continue;
 const n=1+extend(v,pz,s.slice(1)+c);if(n>best){best=n;choice=c;}}
 memo.set(key,best);return best;}
 let marks=0,max=0,witness=null; const W=T-r+1, modulo=[23,29,31,37,41,43,47,53,59].filter(p=>p<=T+2); const hits=new Map, all=new Map; const bitAt=i=>(i&(W-1))===i;const cnt={};function visit(v,j,bit,s,x0){if(j===m){if(!bit)return;const u=Number(v.split(',')[0]), off=[0];for(const d of s)off.push(off.at(-1)+2*(1+Number(d))); const last=off.at(-1);
 const ss=[...s].reverse().join('').slice(1);
 function each(u,vp,s,n,start,dir,pre,word,emit){
 if(n===0){emit(pre,word);return;}
 for(let c=0;c<=5;c++){const v=(u+2*(c+1))%Q, pz=(vp+2*(c+1))%P;if(!on[v]||!pU[pz])continue; const a=A(s+c),t=s.slice(1)+c;
 if((a!==1&&a!==4)||extend(v,pz,t)<n-1)continue;
 each(v,pz,t,n-1,start+dir,dir,pre^+(a===4&&bitAt(start)),word+c,emit);}
 }
 for(let p0=0;p0<P;p0++){if(off.some(x=>!pU[(x+p0)%P]))continue;marks++;const pR=(p0+last)%P,pL=(P-p0)%P;
 const aa=extend(u,pR,s.slice(1)),bb=extend((Q-x0)%Q,pL,ss);if(aa+bb+1<W)continue;
 for(let i=Math.max(0,W-1-aa);i<=Math.min(W-1,bb);i++){if(!bitAt(i))continue;
 each((Q-x0)%Q,pL,ss,i,i-1,-1,0,"",(a,L)=>each(u,pR,s.slice(1),W-1-i,i+1,1,0,"",(b,R)=>{
 if(a===b){const g=[...L].reverse().join('')+s+R; const h=[0];for(const d of g)h.push(h.at(-1)+2*(1+Number(d)));
 all.set(g,1); if(modulo.every(p=>new Set(h.map(x=>x%p)).size<p))hits.set(g,{g,span:h.at(-1),i,x0,p0});
 }
 }));}}
 return;}
 for(const [w,c,k] of g.get(v))if(L.get(w)>=m-j-1)visit(w,j+1,bit^+(k!==0&&((j&(m-1))===j)),s+c,x0);}
 try{for(const [v,l] of L){if(l<m)continue;const [u,...s]=v.split(',').map(Number);const x0=(u+Q-s.reduce((x,y)=>x+2*(y+1),0))%Q;visit(v,0,0,s.join(''),x0);}}catch(e){return {Q,r,m,marks,max,witness,memo:memo.size,error:String(e)}}return {Q,r,T,marks,hot:all.size,admissible:hits.size,witness:[...hits.values()].slice(0,8),memo:memo.size};}

for(const T of [53,54])if(target(2310,8,221,T).hot!==0)throw Error("17-wheel upper");
if(target(2310,8,221,52).hot!==0)throw Error("wrong row origin");
const z=target(2310,19,221,52);
if(z.hot!==8||z.witness.length!==8)throw Error("eight candidates");
for(const w of z.witness){const A=[0];for(const a of w.g)A.push(A.at(-1)+2*(1+Number(a)));
 const guards=[2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53].filter(p=>new Set(A.map(x=>x%p)).size===p);
 if(guards.join(",")!=="19")throw Error("indispensable prime");
}
```
