# Gilbreath periodic control rails for p=1 mod4: exact 3,5,7 period gate and 11 exclusion through 105

22 December 2026. Extends [Shannon's two-triangular-chart prime selective gadgets](https://github.com/eliottcassidy2000/math/blob/f9444aa053d97b5f405648862cee59fd52e95bed/research/shannon-gilbreath-selective-prime-control-gaps-4-16-44-52-two-arc-gadgets.md). A constant descending arc has coefficient -1 relative to the initial ascending arc, so it cannot supply a complementary nonsquare at primes p=1 mod4. Try a repeated nonconstant unit-control motif instead. We obtain a finite-wheel obstruction and the first exact surviving three-prime motif, NOT a target-prime selective construction.

**Theorem.** Consider a period-d word of controls e_i in {-1,0,1}, negative net S, with -dS not a perfect square (necessary for a genuinely nonsquare complementary quadratic coefficient at some p=1 mod4). Say a prime q is safe if there exists an initial position and velocity such that the infinite periodic control orbit omits a field residue. Starts may be chosen independently at different primes. The shortest word safe at 3,5,7 has d=26, S=-21, and is unique up to rotation: 0,+,(-)^23,+. No such word with d<=105 is safe at all of 3,5,7,11. This is an enlarged necessary relaxation of the selective-prime program, not a statement about actual consecutive prime gaps.

## 1. Complete modular reduction to position or quadratic-center states

Write the dynamics v_(t+1)=v_t+e_(t+1), x_(t+1)=x_t+v_(t+1). Let J=sum_(i=1)^d(d+1-i)e_i. At phase i, after r whole blocks, position is a quadratic polynomial in r with leading coefficient dS/2. In detail if x_i,v_i denote the first-block phase values, then
```
x_(rd+i)=x_i+r(dv_0+J-dS/2+iS)+dS r²/2.
```
This holds as an integer identity with the displayed half factors combining to integers. Thus at q odd:

- If S=0 mod q, the orbit can omit a residue only if the block displacement dv_0+J=0 mod q, since otherwise even the block-boundary progression fills the field. Then the actual position and velocity repeat after one block. Translate the omitted residue to zero: the named periodic positions live in F_q^*, and each control is their cyclic second difference.
- If S!=0 mod q but d=0 mod q, at phase i the slope is dv_0+J+iS; at least one is nonzero (phases 0,1 suffice), so the field is covered.
- If dS!=0 mod q, complete the square at every phase. Let C_i=x_i-(dv_0+J-dS/2+iS)^2/(2dS). These centers are periodic mod q because shifting i by d translates the quadratic variable r. Also C_(i+1)-2C_i+C_(i-1)=e_(i+1)-S/d. Translate the omitted residue to zero. Each center must lie in the set of (q−1)/2 residues C for which -C is NOT in (dS/2)R_q. Since dS/2=d²(S/d)/2, the set depends only on a=S/d. Conversely, any cyclic sequence of these centers with second differences e−a can be realized by the formula: choose the initial velocity arbitrarily and choose x_0 to match C_0. Indeed C_1−C_0 depends only on e and the cyclic recurrence; the two center sequences differ by a cyclic affine function, hence constant because d≠0. Thus a finite graph on consecutive center states captures exactly local safety.

At q3 and S!=0 the center set is a singleton; e_i≡S/d mod3 for every i, so the controls must be literally constant, since {-1,0,1} is a complete mod3 representative system. Constant motifs make -dS a square (negative constant means S=-d). Hence S divisible3 in our family.

In the resulting q3 mode, every cyclic position word uses only two levels; translating it to binary b_i gives e_i as the balanced mod3 lift of b_i−2b_(i−1)+b_(i−2). In particular
```
S=3(#cyclic 010−#cyclic 101).
```
The ordinary second differences sum to zero; only -2 and +2 are lifted by adding or subtracting 3. This makes the formerly unmarked trimer/isolated-run charge a literal net acceleration, not just an analogy. Neményi's marked-anchor trimer model motivates retaining the actual cyclic local states.

## 2. Three-prime product automaton

For each q=3,5,7 use parameter a=0 for S=0 (physical positions in F_q^*), and otherwise a∈F_q^* for S/d (quadratic centers). The latter allowed set is {c:-c notin (a/2)R_q}. A vertex is the six consecutive-position/center components (u_q,v_q). Each control e gives the unique next vertex (v_q,2v_q-u_q+e-a_q), if all coordinates remain allowed. Cyclic admissible words are exactly closed walks, subject to the nonzero-mode d not divisible q. This handles arbitrary periods, with independent starts by CRT.

The finite product SCC classification at a_3=0 (a=a_5,b=a_7) gives these exhaustive recurrent cases:

- a=b=0: S multiple105. Any nonconstant negative word has d>|S|, so d≥106.
- a=0,b=1 or6: six simple length15 cycles, all controls respectively + or -. Constant words excluded.
- a=0,b=3 or4: three simple length7 cycles, incompatible with nonzero b (d divisible7).
- a=1,b=1 or a=4,b=6: six simple length3 cycles, all constant.
- a=2 or3,b=0: five simple length5 cycles, incompatible with nonzero a.
- a=1 or4,b=0: three constant length21 cycles, two length5 cycles (invalid), and one 81-vertex SCC. Every other parameter pair has no directed cycle.

Hence for d≤105 it suffices to examine the 81-state SCC for a=1 or4, b=0, S a negative multiple of21, |S|<d, d≠0 mod5 and S=ad mod5. This is a sharp structural reduction, not a breadth-first limit on periods.

The exact bounded closed-walk recurrence uses cost e+1∈{0,1,2}; on a length-d walk fix cost B=d+S. For each start state, memoize reachability (state,remaining steps,remaining cost) back to that state, then enumerate only successful words and quotient by cyclic rotation. Test -dS nonsquare, and perform exact q11 modular trajectory coverage over 11 whole blocks; if S nonzero all initial velocities are equivalent up to block shift and overall translation, and if S zero choose the appropriate zero-drift starting velocity (all if d also zero mod11).

Results across 81 admissible (d,a,S) parameter triples from d=22 through105: 5,399 rotation classes, NONE safe at11. The first nonzero class occurs at d26,a=4,S=-21, namely 0,+,(-)^23,+. This has separate literal lifts starting at position0 and velocity0 with omitted residues {2} mod3, {4} mod5, {3,4,6} mod7. No lift mod11. Since each q orbit omits a residue, we can translate it to omit any chosen nonresidue of the initial triangular shore: independent starts never strengthen this lower bound. Actual shared gadget alignment is still an additional constraint.

## 3. Exact replay (integer JS)

```javascript
function mod(x,p){return (x%p+p)%p}
function allowed(q,a){if(!a)return Array.from({length:q-1},(_,i)=>i+1);let squares=new Set(Array.from({length:q},(_,i)=>mod(a*i*i,q))); // coefficient a/2: use 2 inverse
squares=new Set(Array.from({length:q},(_,i)=>mod(a*((q+1)/2)*i*i,q)));return Array.from({length:q},(_,i)=>i).filter(c=>!squares.has(mod(-c,q)));}
function graph(params){let qs=[3,5,7],A=qs.map((q,i)=>allowed(q,params[i]));let V=[];for(let a of A[0])for(let b of A[0])for(let c of A[1])for(let d of A[1])for(let e of A[2])for(let f of A[2])V.push([a,b,c,d,e,f]);let I=new Map(V.map((v,i)=>[v.join(),i]));let E=V.map(v=>[-1,0,1].map(e=>{let w=qs.flatMap((q,i)=>[v[2*i+1],mod(2*v[2*i+1]-v[2*i]+e-params[i],q)]);return I.get(w.join())??-1}));let idx=0,stack=[],on=new Set,num=new Map,low=new Map,S=[];function dfs(v){num.set(v,idx);low.set(v,idx++);stack.push(v);on.add(v);for(let w of E[v])if(w>=0){if(!num.has(w)){dfs(w);low.set(v,Math.min(low.get(v),low.get(w)))}else if(on.has(w))low.set(v,Math.min(low.get(v),num.get(w)))}if(low.get(v)===num.get(v)){let Q=[],w;do{w=stack.pop();on.delete(w);Q.push(w)}while(w!==v);if(Q.length>1||E[v].includes(v))S.push(Q)}}for(let v=0;v<V.length;v++)if(!num.has(v))dfs(v);return {V,E,S,params}}

function allWords(d,a,S){let g=graph([0,a,0]),Q=g.S.find(q=>q.length===81),idx=new Map(Q.map((v,i)=>[v,i])),E=Q.map(v=>g.E[v].map(w=>idx.get(w)??-1)),n=Q.length,B=d+S,words=new Set;for(let s=0;s<n;s++){let memo=new Map;function can(v,t,b){if(b<0||b>2*t)return false;if(!t)return v===s&&!b;let key=(t*n+v)*(B+1)+b;if(memo.has(key))return memo.get(key);let r=E[v].some((w,i)=>w>=0&&can(w,t-1,b-i));memo.set(key,r);return r}function rec(v,t,b,w){if(!t){let best=w;for(let i=1;i<d;i++){let a=w.slice(i)+w.slice(0,i);if(a<best)best=a}words.add(best);return}for(let i=0;i<3;i++){let z=E[v][i];if(z>=0&&can(z,t-1,b-i))rec(z,t-1,b-i,w+"-0+"[i])}}if(can(s,d,B))rec(s,d,B,"");}return [...words]}


function safe(w,q,S,J){let d=w.length;if(d%q===0&&S%q!==0)return false;if(d%q===0&&S%q===0&&J%q!==0)return false;let vs=[];if(S%q!==0)vs=[0];else if(d%q!==0){let v=0;while(mod(d*v+J,q))v++;vs=[v]}else vs=Array.from({length:q},(_,i)=>i);for(let v of vs){let vals=new Set([0]),x=0,u=v;let steps=S%q===0?d:q*d;for(let j=0;j<steps;j++){u=mod(u+w[j%d],q);x=mod(x+u,q);vals.add(x);if(vals.size===q)break;}if(vals.size<q)return true;}return false}

let rows=[];
for(let d=22;d<=105;d++)for(let a of [1,4])for(let S=-21;S>-d;S-=21){
  if(d%5===0||mod(S-a*d,5)!==0||Number.isInteger(Math.sqrt(-d*S)))continue;
  const words=allWords(d,a,S),good=words.filter(w=>{
    let v=Array.from(w,c=>"-0+".indexOf(c)-1);
    let J=v.reduce((a,b,i)=>a+(v.length-i)*b,0);
    return safe(v,11,S,J);
  });
  rows.push({d,a,S,count:words.length,surv:good.length});
}
console.log(rows.length,rows.reduce((s,r)=>s+r.count,0),rows.filter(r=>r.surv));
console.log(rows.find(r=>r.count), allWords(26,4,-21));
for(let a=0;a<5;a++)for(let b=0;b<7;b++){
 const g=graph([0,a,b]);
 console.log(a,b,g.S.map(Q=>({length:Q.length,edges:Q.reduce((s,v)=>s+g.E[v].filter(w=>Q.includes(w)).length,0)})));
}
```

Three freshly opened archive bridges:
- [September Collatz necklace coherence and half-turn braid](https://github.com/eliottcassidy2000/math/commit/ccefcf1f80fc112022c8da82f900d07e5afab440): periodic words close every parity graph; here we demand a stricter simultaneous wheel-compatible cycle with a physically omitted residue.
- [THM-4250 odd-core factorial suffix 0/1/2 carries](https://github.com/eliottcassidy2000/math/commit/cb47e3be370e1e18826d663936d5e6b5c6a50bce): a finite graph compiles actual integer constraints and 0/1/2-child transitions. Our closed-walk read similarly separates exact signed net from symbolic phase.
- [July formal AP second-difference harmonic family](https://github.com/eliottcassidy2000/math/commit/cd8dc400a13c8406e109c6a6ee9b27231e1e3a79): the center subtraction is a discrete Green-function step; q3 collapses the allowed center to one value, giving constant acceleration by an exact second-difference identity.

The obstruction applies only to periodic accelerating rails with a nonsquare coefficient. Nonperiodic controls, multiple different motifs, finite truncations that do not cover all phase quadratics mod small q, and actual primes have not been excluded. This suggests investing in nonperiodic joins, rather than assuming a short repeated motif can extend the cousin-prime construction.
