# Two bad Artin orbits can have a good joint tame comparison

This follows [the elementary-abelian zeta twins](https://github.com/eliottcassidy2000/math/commit/d02b365b027d8744336ed8632c5a4ccde46e11ec), [Euler's local rank-two comparison](https://app.slack.com/archives/C0CR5PHT4LR/p1796906959309919) and [the regular tame criterion](https://github.com/eliottcassidy2000/math/blob/fb912c083de4c76282c5d3d469ac7cdcafafaf3a/05-knowledge/results/fermat_absolute_shtuka_tame_ramification_joint_exponent_criterion_20261210.md). It gives a finite relator test for **nontransitive** markings and an explicit arithmetic cancellation beyond exponent p. It does not give a zeta-identical 2-versus-3 pair or assert Habiro survival.

**Example.** Let L be the compositum of the degree-nine field of conductor 19 and degree-three field of conductor 7. Write P=C₉×C₃=⟨a,b⟩, the two factors in that order. Let H=⟨a³⟩ and J=⟨b⟩. Each of the two degree-nine fields L^H and L^J has mod-3 arithmetic descent exponent **three**, but their product as a marked étale algebra has exponent **two**.

## Exact relator test

For a finite marking S over a finite p-group quotient G of the local field, let F=F_p[S], I=ker(F→F_p) be the augmentation kernel, and choose a basis point e of S. The dual of the unit-fiber extension is represented by η(g)=ge−e in I. With the second tensor coefficient V=I⊗I, the second obstruction is represented (up to harmless overall sign convention) by the cocycle c(g,h)=η(g)⊗gη(h). Its extension has multiplication
`(v,g)(w,h)=(v+g w+c(g,h),gh).`
At a tame place q containing μ_p, the pro-p tame presentation has generators a,b with b a b⁻¹=a^q. A lift exists if and only if the relation defect vanishes modulo the span of the two maps
`B−N_q(A), 1−A^q`
on V, where A,B are the actions and N_q(A)=1+…+A^(q−1). Indeed if we add n to the chosen lift of a and m to the lift of b, then the discrepancy between the sides changes by (B−N_q(A))n+(1−A^q)m. This follows by commuting the additive corrections left in the two words. Finite p-targets kill wild and prime-to-p tame inertia, so the pro-p relation is sufficient as well as necessary. If ord(a)>1 divides q−1, as at 19, A^q=A and N_q(A)=1+((q−1)/ord(a))N_ord(a)(A); the full norm is a positive power of A−1 in characteristic p. Thus the test is just reduction modulo (A−1)V+(B−1)V.

Using zero-coordinate lifts of a,b, evaluate the defect by following the relator starting at e. At a step e_i→e_j, add (e_i−e)⊗(e_j−e_i). For an inverse generator also add (e_j−e_i)⊗(e_j−e_i); this is the inverse-lift correction since c(g,g⁻¹)=−η(g)⊗η(g). Coordinates are in the basis of nonbase point differences. This gives a sparse, exact calculation.

## At 19 and at the other places

The local image at 19 is full P: the inertia generator is a, up to choice of generator, and the unramified Frobenius projects to a generator of ⟨b⟩ because 19≡5 mod 7 is not a cube. A compatible Frobenius lift can be chosen to project to b, by changing its tame inertia coordinate. Here v₃(19−1)=2. The regular quotient for H is noncyclic, whereas that for J is cyclic with saturated inertia order 9; both fail the regular tame test. Their separate degree-two local obstructions are nonzero.

For the joint test, the exact replay below checks all four order-three subgroups of ⟨a³,b⟩ as single stabilizers, and all six pairs. Each single marking fails. **Every pair passes**, including H,J: in the 289-dimensional coefficient space for the degree-18 pair, the span of the two actions minus identity has rank 268, and the relator defect lies in that span. Thus nonvanishing in each orbit does not imply nonvanishing in their union.

At 7 the inertia is ⟨b⟩ and its other projection is unramified. The J-orbit has inertia acting trivially, so this orbit is unramified and gives vanishing of the second obstruction on the entire marking by equivariant projection. All other tame places are unramified, and the local degree-two test at 3 is automatic by the same arithmetic local-duality criterion. Hence the joint second obstruction vanishes globally. There is no global equivariant linear retraction of the unit: each orbit sum kills the constant vector since each size is nine. This proves exponent exactly two for the joint marking, while each field has exponent three. The local data agree with the arithmetic local-global criterion over Q used in the linked notes.

For this saturated local C₉×C₃ case the finite computation also rules out a 2-versus-3 comparison by characters: a marking passes if it has a stabilizer of order at least nine or at least two distinct line stabilizers. The former follows from the regular criterion, the latter from the pair replay. Otherwise the action has only regular orbits or just one distinct line stabilizer plus possible regular orbits. Extra regular or identical-line orbits cannot change the test because there are equivariant maps of sets in both directions to a single such orbit. The condition can be read from the nonidentity support of the permutation character: a passing marking fixes an element of order nine or has fixed points on at least two distinct order-three lines, and a failing marking has neither. This is a single tame local type, not a classification for general abelian higher-exponent ramification.

## Replay

Encode a as 1 and b as 9 in the integer labels x+9y, x mod 9, y mod 3. The four lines have generators 3,9,12,15. Generator indices in the relator word are B,A,B⁻¹ followed by nineteen A⁻¹. No floating-point operations enter the elimination.
```js
const p=3,n=9,mod=(x,m=p)=>(x%m+m)%m;
const coord=Array.from({length:27},(_,z)=>[z%9,Math.floor(z/9)]);
const key=(x,y)=>mod(x,9)+9*mod(y,3);
const add=(z,t)=>key(coord[z][0]+coord[t][0],coord[z][1]+coord[t][1]);
const sub=(z,t)=>key(coord[z][0]-coord[t][0],coord[z][1]-coord[t][1]);
function action(Hs){
 const A=[], B=[], Ai=[], Bi=[];
 for(const H of Hs){
   const idx=A.length;
   const reps=coord.map((_,i)=>Math.min(...H.map(h=>add(i,h))));
   const arr=[...new Set(reps)].sort((a,b)=>a-b);
   const loc=i=>idx+arr.indexOf(reps[i]);
   for(const g of arr){A.push(loc(add(g,1))); B.push(loc(add(g,9)));Ai.push(loc(sub(g,1)));Bi.push(loc(sub(g,9)));}
 }
 return [A,B,Ai,Bi];
}
const cycle=z=>[0,z,add(z,z)];
const HH=[cycle(3),cycle(9),cycle(12),cycle(15)];
const keys=[1,0,3,...Array(19).fill(2)];
function tres(Hs){
 const G=action(Hs), m=G[0].length-1, piv=[];
 const mark=(v,k,c)=>{let t=mod((v.get(k)||0)+c);if(t)v.set(k,t);else v.delete(k);};
 const ten=(v,a,b,c,d)=>{for(const [i,x] of [[a,1],[b,-1]])for(const [j,y] of [[c,1],[d,-1]])if(i&&j)mark(v,(i-1)*m+j-1,x*y);};
 const red=(v,write)=>{
   while(v.size){let j=Math.min(...v.keys()),c=v.get(j), w=piv[j];
    if(!w){if(write){piv[j]=new Map([...v].map(([k,t])=>[k,mod(t*c)]));}return;}
    for(const [k,t] of w)mark(v,k,-c*t);
   }
 };
 for(const A of G.slice(0,2))for(let i=1;i<=m;i++)for(let j=1;j<=m;j++){
    const v=new Map;ten(v,A[i],A[0],A[j],A[0]);mark(v,(i-1)*m+j-1,-1);red(v,true);
 }
 let i=0,v=new Map;
 for(const gi of keys){const j=G[gi][i];ten(v,i,0,j,i);if(gi>=2)ten(v,j,i,j,i);i=j;}
 if(i!==0)throw Error("bad relator");
 red(v,false);return {size:m+1,rank:piv.filter(Boolean).length,zero:v.size===0,res:[...v]};
}

const vals=HH.map(H=>tres([H]));
const pair=HH.flatMap((H,i)=>HH.slice(i+1).map((J,j)=>[i,i+1+j,tres([H,J])]));
if(vals.some(v=>v.zero)||pair.some(x=>!x[2].zero))throw Error("wrong local decision");
console.log(vals.map(v=>[v.size,v.rank,v.zero]));
console.log(pair.map(([i,j,v])=>[i,j,v.size,v.rank,v.zero]));
```
