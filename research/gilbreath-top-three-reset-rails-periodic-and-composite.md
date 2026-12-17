# The top three Gilbreath reset endpoints cannot sustain a complete prime rail

This extends the [top-two classification](https://github.com/eliottcassidy2000/math/blob/87ae6c2cc8816c12776228255429aea377a71304/research/gilbreath-top-two-reset-rails-eventually-periodic-and-composite.md) to include the endpoint S−3. Here a prime rail is a strictly increasing prime-valued tape, not necessarily consecutive primes; completeness means the whole reset interval still resets, not just the chosen endpoint.

**Result.** Every infinite complete rail choosing among S+1, S−1 and S−3 is eventually periodic in its endpoint choices, with period at most five. There are ten possible recurrent words up to rotation in the necessary nine-mark automaton. Every such rail contains infinitely many composites if it contains infinitely many primes. In particular no such rail is an infinite prime rail, from any complete seed.

## The third control and the finite obstruction

Write x=(x_0,…,x_(m−1)) for the even edge drivers divided by two, from the wall outward, and A for their sum. Write e=+1,0,−1 for the three choices, so q=p+2(A+e). For any strict append, the new vector is exactly
```
 x'_i = abs(e + sum_{j<i} x_j),    0 ≤ i ≤ m.
```
For e≥0 this is the known straight Pascal rule. For e=−1 the incoming carry is A−1. While the remaining old suffix sum in this ordering is positive, the old outer-to-inner fold just subtracts its driver. Once the remaining sum is zero, that step reflects a deficit of one, and every later old driver is zero. This proves the absolute-prefix formula including its leading zero regime. The actual wall stays 1 because the last half-height x'_0 is either zero or one.

Completeness is the inequality x_i≤1+sum_(j<i)x_j at every position. The first k positions after k moves depend *only* on the last k controls; the recursion for position i uses strictly earlier input positions. For k=9, enumerate all 3^9 possible words and retain those with a complete first nine positions (5,035 words). Put in an arrow if a one-symbol shift stays in the retained set. Every true infinite complete rail eventually traces an infinite path in this graph. The exact strongly connected components containing cycles are single directed cycles. The list of rotation representatives is
```
 +    0    -
 +0   +-   -0
 0--  0---  +-00  00---
```
The finite-state description certifies necessity: there is no claim that all these controls occur on actual prime tapes, or that the nine-entry screen suffices at all finite lengths. Any infinite path in this finite graph eventually stays in one strongly connected component, so it eventually goes around one of the displayed cycles.

## Eventually periodic controls force composite returns

First consider an eventually periodic control schedule of period P in {-1,0,1} with at least one nonzero in its repeating block. The linear part of the update is strict prefix summation. In the lower move, the correction to e+prefix is +2 at exactly the positions j whose preceding prefix is zero. The leading-zero run of the current vector is the trailing run of zero controls, once a nonzero control has occurred: nonzero controls make the first entry 1; a zero control shifts the first nonzero entry one place to the right. Thus the correction has bounded support in j and is eventually periodic in time at every such position. A schedule eventually all zero has no correction and can use the same argument below.

For completeness, the following generating-function calculation proves the needed recurrence, even in the presence of the lower-move correction. Let z count steps, let A(z) generate the totals A_n, and let E(w)=sum_(h≥1)e_h w^h. Write F_j(w) for the series of the additive *correction* at position j on step h, similarly indexed. Put w=z/(1−z). A unit added at position j in row h contributes
```
 z^h / (1−z)^(m+h−j)
```
to A(z): after n−h strict prefix updates its total coefficient is binom(m+n−j−1,n−h), by two elementary hockey-stick sums (or directly by summing the strict Pascal column). Taking the initial condition, the constant forcing across each row, and the finitely supported correction separately gives
```
 A(z) = sum_j x_j/(1−z)^(m−j)
      + ((1−z)^(-m) E(w) − E(z))/z
      + sum_j (1−z)^(j−m) F_j(w).
 P(z) = (p_0 + 2z A(z) + 2E(z))/(1−z).
```
Here P(z) generates the endpoints p_n. The correction sum is finite, including the finitely many preperiod corrections. Eventually periodic coefficient series have denominator dividing 1−z^P. Hence an integral denominator for the endpoint series uses only powers of (1−z), (1−z^P), and ((1−z)^P−z^P), with constant term 1. The displayed division by z is removable. The last factor has leading coefficient −2 for P odd, and leading coefficient of magnitude P for P even. All these denominators therefore have invertible leading and constant coefficients modulo any prime greater than max(2,P).

Once the numerator transient is past, the endpoint residues evolve by an invertible finite recurrence modulo each such prime. Pick any sufficiently late prime value p_n of a strictly increasing infinite rail. Modulo p_n the recurrence state returns infinitely often, each time repeating a zero residue at the corresponding site. These later endpoints exceed p_n and are divisible by it. This extends the [periodic top-two obstruction](https://github.com/eliottcassidy2000/math/blob/f3f9dfb8a4bdc0a378e1772637b6d73b916ea23d/research/gilbreath-periodic-upper-reset-controls-force-composites.md) to the reflected third choice.

## The finite tree starting from (2,3)

The two maximal complete prime branches are
```
 2,3,5,7,11,19
 2,3,5,7,11,17,29,59.
```
If completeness is dropped but the three controls are still required, the maximal prime branches instead end at 101, 103 and 131, each after seven appends from (2,3). This is a finite calculation, not needed for the arbitrary-seed theorem. The result does not constrain endpoints farther inside the reset interval.

## Exact replay

```js

function graph(k){
 const vec=(n,k)=>{const es=[];for(let j=0;j<k;j++){es.push(n%3-1);n=Math.floor(n/3)}return es.reverse()};
 const mk=3**(k-1),N=3*mk, live=new Uint8Array(N), der=(x,e)=>{let S=0;return [Math.abs(e),...x.map(a=>{S+=a;return Math.abs(S+e)})].slice(0,k);};
 const ok=x=>{let s=1;for(const a of x){if(a>s)return false;s+=a;}return true;};
 for(let w=0;w<N;w++){let x=[];for(const e of vec(w,k))x=der(x,e);live[w]=+ok(x);}
 const O=w=>[0,1,2].map(j=>(w%mk)*3+j).filter(u=>live[u]);
 let num=0;const ti=new Int32Array(N).fill(-1),lo=new Int32Array(N),inSt=new Uint8Array(N),st=[],comp=[];
 function dfs(w){ti[w]=lo[w]=num++;st.push(w);inSt[w]=1;for(const u of O(w))if(ti[u]<0){dfs(u);lo[w]=Math.min(lo[w],lo[u]);}else if(inSt[u])lo[w]=Math.min(lo[w],ti[u]);if(lo[w]===ti[w]){const a=[];let u;do{u=st.pop();inSt[u]=0;a.push(u);}while(u!==w);if(a.length>1||O(w).includes(w))comp.push(a);}}
 for(let w=0;w<N;w++)if(live[w]&&ti[w]<0)dfs(w);
 return {k,live:live.reduce((a,b)=>a+b),C:comp.map(a=>[a.length,a.reduce((s,w)=>s+O(w).filter(u=>a.includes(u)).length,0),a.slice(0,6).map(z=>vec(z,k).map(s=>"-0+"[s+1]).join(""))])}
}
const a=graph(9);
if(a.live!==5035||a.C.some(([v,e])=>v!==e)||
   a.C.map(x=>x[0]).sort().join()!=='1,1,1,2,2,2,3,4,4,5')throw Error('cycles');
console.log(a);
function prime(q){if(q<2)return false;for(let d=2;d*d<=q;d++)if(q%d===0)return false;return true}
function go(p,x,t,cert){
 const A=x.reduce((s,v)=>s+v,0),out=[];
 for(const e of [1,0,-1]){
  const q=p+2*(A+e);if(q<=p||!prime(q))continue;
  let S=e,R=1;const Y=[Math.abs(e),...x.map(v=>Math.abs(S+=v))];
  if(cert&&Y.some(v=>{const fail=v>R;R+=v;return fail;}))continue;
  out.push(...go(q,Y,t.concat(q),cert));
 }
 return out.length?out:[t];
}
console.log(go(3,[],[2,3],true),go(3,[],[2,3],false));
```
