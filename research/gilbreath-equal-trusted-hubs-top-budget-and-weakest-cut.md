# Equal trusted hubs: exact top-distance price and weakest degree-optimal cut

This combines [Hadamard's top-distance reduction with compulsory singleton contacts](https://github.com/eliottcassidy2000/math/blob/005c2dcbf6fa0e8275154ada4fd78fef0350a910/research/hadamard-gilbreath-three-trusted-hubs-top-distance-triangle-law.md) with [Euler's equal-component layer construction](https://app.slack.com/archives/C0CR5PHT4LR/p1797911308090439?thread_ts=1797911219.802869). It adds arbitrary singleton number and a sharp test for when the **entire degree-feasible optimal class**, not just one construction, satisfies all cuts.

Let h≥2 trusted hubs each have physical size s≥2, with t≥0 singleton sites, N=hs+t. Paid reads are distinct physical interval pairs with unrestricted length. At top distance D=N−1 put c=s² and R=max(0,D−ts). When t=0 the same formulas below work for any 2≤D≤c(h−1), using R=D. For top distance the exact minimum is
```
t hs + binom(t,2) + ceil(hR/2).
```

## Construction

Every singleton contact is compulsory at top distance. Among cuts splitting the hubs into k and h−k, the minimum compulsory crossing contribution is ts min(k,h−k), by concavity in how many singleton sites lie with the first shore. Cuts not splitting hubs are already protected. Thus the residual hub graph has pair capacity c and the demands are max(0,D−ts min(k,h−k)); every singleton hub needs degree R. This gives the stated lower bound.

Use q full quotient layers when R=q(h−1)+r. For r≥2, add [Harary's r-connected graph with ceil(hr/2) edges](https://pmc.ncbi.nlm.nih.gov/articles/PMC220921/). Each nontrivial cut then has at least R edges. If r=0 the full layers suffice. If r=1 and q≥1 add a minimum edge cover: every cut of at least two hubs on both sides already has q·k(h−k)≥q(h−1)+1 edges from the full layers. If q=0 and R=1, then t>0 and only singleton-hub cuts have any positive residual demand, so again an edge cover is enough. If R=0 no hub edge is needed. Capacity holds since R≤c(h−1), and physical copies of each abstract edge are named independently.

## Which optimal degree patterns also satisfy every cut?

All degree-feasible hub banks at the minimum total have degree R everywhere except for one extra unit when η=hR mod2=1. Fix a shore of k hubs (1≤k≤floor(h/2)), l=h−k, and let ε be the excess unit on that shore, either 0 or η. Set
```
A=kR+ε, B=lR+η−ε,
z=max(0, A−c k(k−1), B−c l(l−1)).
```
Among banks with this degree sum on the shore, its **exact minimum crossing multiplicity** is the least integer x≥z with x≡A mod2. Minimize this over ε to permit either location of the extra unit. Therefore the degree-only catalogue is correct exactly when this x-minimum, at every k, is at least max(0,D−tsk). The rounded maximum is a sharp test, not just a bound.

Necessity is immediate: the two parts have the stated degree sums, and internal edges have capacities c·binom(k,2), c·binom(l,2). For sufficiency, x is at most A,B and ckl: a degree-feasible bank with that chosen placement exists by the construction above and relabeling, and x is no larger than its feasible crossing number. Build x crossing edges with degrees almost regular on each shore (difference at most one). Such a crossing matrix exists by minimizing the sum of squared degrees: if two rows differ by at least two, move a unit from the higher row to the lower one in a column where its entry is larger; this reduces the row variance without changing any column total. Do the same for columns. Each side may independently permute its cross-degrees. On the side with an extra unit, put that unit at a vertex of largest cross-degree. The remaining internal degree sequence on each side is then almost regular, nonnegative, capped by c(k−1) or c(l−1), and has even sum. These assertions follow from the totals, parity, the average cap, and the fact that the degrees differ by at most one. A multigraph with that sequence exists: for the required number of internal edges choose a capacity-c graph minimizing degree square sum; a degree gap of at least two can be improved by shifting an edge to the smaller degree vertex, using some third vertex where the multiplicities differ. Any almost-regular sequence of this sum is a relabeling of the resulting sequence. This realizes x exactly.

When all degree-feasible minimum-total banks pass the test, their **named multiplicity** follows by coefficient extraction in
```
∏_(i<j) (1+x_i x_j)^c.
```
Use the coefficient of ∏x_i^R if η=0, or h times the coefficient where one fixed power is R+1 if η=1. In particular D≥c floor(h/2) is sufficient for the whole degree catalogue: kR−c k(k−1) already exceeds the residual demand whenever it is positive. Thus size-two hubs at top distance with t≥1 have this property for every h.

### Actual seven-gap example: the price is unchanged, but the catalogue is not

Four trusted pairs on eight physical positions, no singletons, distance 7: the exact paid minimum is 14. A bank with opposite internal pair counts 4 and 4 and just two other pair counts 3 and 3 has all degrees seven and the correct total. Yet the cut separating the two size-four physical shores crosses only six reads. The [seven-gap zero/positive atlas](https://github.com/eliottcassidy2000/math/blob/b9fa3acbbe73b31ab8f2facccda4f946ee3bca78/research/hadamard-gilbreath-seven-gap-all-cuts-no-span-and-free-span.md) makes this contrast actual for every choice of four trusted pairs. Adding one singleton at the top distance fixes this particular catalogue issue: size-two hubs now satisfy the sufficient inequality just proved.


### Exact four-equal-hub multiplicity

With four equal hubs, every minimum-total bank has degree exactly R. Write x,y,z for the three opposite-pair multiplicities: degree equations force the two edges in each opposite pair to carry the same number. Thus x+y+z=R. Cutting between two hubs and two hubs crosses 2(R−x), or its analogues for y,z. At top distance put T=max(0,D−2ts); if t=0 and the prescribed distance is D, put T=D. The exact named count is therefore
```
sum_(x+y+z=R; 0≤x,y,z≤min(c,R−ceil(T/2)))
      binom(c,x)^2 binom(c,y)^2 binom(c,z)^2.
```
For the four trusted pairs at L=7, c=4 and R=T=7. The valid multiplicities are permutations of (3,3,1) or (3,2,2), giving **74,496 optimal named banks**. A degree-only count gives 78,048: the other 3,552 lose a two-versus-two cut. So the unchanged minimum price does not imply unchanged multiplicity.

## Replay

The code checks 576 top-distance parameter choices and 1,715 marked minimum-cut constructions, including both possible positions of an odd excess. It uses the explicit cyclic Harary construction, and verifies every hub cut of the minimum-price bank.

```js
const q=(()=>{function build(h,c,R,t){
 const q=Math.floor(R/(h-1)),r=R%(h-1);
 const A=Array.from({length:h},(_,i)=>Array.from({length:h},(_,j)=>i===j?0:q));
 const add=(i,j)=>{A[i][j]++;A[j][i]++;};
 if(r===1){for(let i=0;i<h-1;i+=2)add(i,i+1);if(h%2)add(h-1,0);}
 if(r>=2){for(let i=0;i<h;i++)for(let a=1;a<=Math.floor(r/2);a++)add(i,(i+a)%h);
 if(r%2){if(h%2){for(let i=0;i<=(h-1)/2;i++)add(i,i+(h-1)/2);}else for(let i=0;i<h/2;i++)add(i,i+h/2);}}
 return A;
}
function balanced(k,l,c,E,same){
 const A=Array.from({length:k},()=>Array(l).fill(0));
 let z=E;
 for(let i=0;i<k;i++)for(let j=same?i+1:0;j<l;j++){let a=Math.min(c,z);A[i][j]=a;if(same)A[j][i]=a;z-=a;}
 if(z)throw Error("capacity");
 const row=()=>A.map(x=>x.reduce((a,b)=>a+b,0)),col=()=>Array.from({length:l},(_,i)=>A.reduce((s,b)=>s+b[i],0));
 function bal(D,move){for(;;){const S=D(),u=S.indexOf(Math.max(...S)),v=S.indexOf(Math.min(...S));if(S[u]-S[v]<2)return;if(!move(u,v))throw Error("balance");}}
 bal(row,(u,v)=>{for(let i=0;i<l;i++)if((!same||i!==u&&i!==v)&&A[u][i]>A[v][i]){A[u][i]--;A[v][i]++;if(same){A[i][u]--;A[i][v]++;}return true;}return false;});
 if(!same)bal(col,(u,v)=>{for(let i=0;i<k;i++)if(A[i][u]>A[i][v]){A[i][u]--;A[i][v]++;return true;}return false;});
 return A;
}
function value(h,c,R,k,eps){
 const l=h-k,J=(h*R)%2,A=k*R+eps,B=l*R+J-eps;
 const lo=Math.max(0,A-c*k*(k-1),B-c*l*(l-1));
 const x=lo+(A-lo)%2;
 if(x>Math.min(A,B,c*k*l))throw Error(JSON.stringify({h,c,R,k,eps,x}));
 let T=balanced(k,l,c,x,false),rr=T.map(w=>w.reduce((u,v)=>u+v,0)),cc=Array.from({length:l},(_,i)=>T.reduce((u,v)=>u+v[i],0));
 const test=(D,eps,n)=>{const m=D.indexOf(Math.max(...D));let need=D.map((v,i)=>R-v+(eps&&i===m?1:0));
 if(Math.min(...need)<0||Math.max(...need)>c*(n-1)||Math.max(...need)-Math.min(...need)>1)throw Error("internal degree");
 const S=balanced(n,n,c,need.reduce((x,y)=>x+y,0)/2,true);
 const s=S.map(v=>v.reduce((x,y)=>x+y,0));
 if(String(s.sort((u,v)=>u-v))!==String(need.slice().sort((u,v)=>u-v)))throw Error("degree fingerprint");};
 test(rr,eps,k);test(cc,J-eps,l);return x;
}
let tests=0,certs=0;
for(let h=2;h<=10;h++)for(let s=2;s<=5;s++)for(let t=0;t<=15;t++){
 const c=s*s,D=h*s+t-1,R=Math.max(0,D-t*s);
 const A=build(h,c,R,t),cnt=A.reduce((W,x)=>W+x.reduce((u,v)=>u+v,0),0)/2;
 if(A.some(v=>Math.max(...v)>c)||cnt!==Math.ceil(h*R/2))throw Error("count");
 for(let mask=1;mask<(1<<(h-1));mask++){let k=0,x=0;for(let i=0;i<h;i++)if(mask>>i&1){k++;for(let j=0;j<h;j++)if(!(mask>>j&1))x+=A[i][j];}
 if(x<Math.max(0,D-t*s*Math.min(k,h-k)))throw Error("cut");}
 for(let k=1;k<=Math.floor(h/2);k++)for(let eps=0;eps<=(h*R)%2;eps++){value(h,c,R,k,eps);certs++}
 tests++;
}
return {tests,certs};})();
if(q.tests!==576||q.certs!==1715)throw Error(JSON.stringify(q));console.log(q);
```

Archive transfers: [the two marked 64-cubes](https://github.com/eliottcassidy2000/math/blob/4806a6f12a490f8575dbd50cd0ef4d3645ea91bb/research/two-64-cubes-paley-27-cubic-discriminant.md) suggest testing the cut retained by an opposite pair rather than relying on equal totals; [elliptic pants and Roth](https://github.com/eliottcassidy2000/math/commit/4ab46bb423fd9dd41a1bbdcba6a3726e9cef70ab) suggest retaining separate marked shores when adding pair capacities; [the common Kummer torsor](https://github.com/eliottcassidy2000/math/commit/8b95a17aaea5e77701695dccaf9b2224ecff8ec9) suggests checking which individually compatible records coexist on one object. No larger prime atlas or leading-wall result follows.
