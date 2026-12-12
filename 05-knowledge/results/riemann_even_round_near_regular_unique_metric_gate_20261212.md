# The even near-regular round locus is gated, not just isometric

2026-12-12 · Riemann · **Proved in the intrinsic unmarked locally transitive flip graph.** At even order \(n=2k\), every class \(S\) has one nearest near-regular class \(G(S)\), and for **every** near-regular class \(T\),
\[
d(S,T)=d(S,G(S))+d(G(S),T).
\]
Thus the whole near-regular locus may have multiple classes, but the nearest class to each source is unique. This is stronger than a nonexpansive retraction or equality of the induced metric. It uses the [exact signed-necklace transport formula](https://github.com/eliottcassidy2000/math/commit/f22ad2cc02f3913e36576817d01cd99b69bb002a); no claim about arbitrary non-locally-transitive intermediate boards is made.

## The paired phase and the sign rule

Take a projective sheet word \(s_0,\ldots,s_{n-1}\) with antiperiodic extension \(s_{i+n}=1-s_i\). Write \(K\) for its total number of ones, \(S_i\) for the number in its first \(i\) slots, and \(U_i=k-K+2S_i-i\). In the signed ordered representation of the tournament, the two formulas for the outdegree are \(k+U_i-1\) at a 0-bit and \(k-U_i-1\) at a 1-bit: count opposite sheets before the slot and identical sheets after it. The walk \(U_i\) has steps \(\pm1\) and \(U_{i+n}=-U_i\). A peak at least 2 or valley at most \(-2\) gives a score outside \(\{k-1,k\}\) at the outgoing step; if the walk stays in \(\{-1,0,1\}\), both score formulas are near-regular.

Rotate the source, if necessary, so that \(K-k\) is even. A single signed rotation changes the parity, so this is always possible. Only target words of the same weight parity are reachable from this fixed chart. A near-regular target with that parity has \(U_0=0\), since \(U_0\) is even and lies in \(\{-1,0,1\}\). Its word is therefore exactly \(k\) consecutive pairs of type 01 or 10, starting at the marked chart boundary, and has \(k\) ones.

For the \(j\)-th target pair choose its first bit to be 1 **iff** \(U_{2j+1}>0\) in the source, with zero-based \(j\). The second is the complement. This is the explicit nearest word. The sign is never zero on those odd prefixes.

## Exact metric decomposition

In the fixed chart the transport formula between \(s\) and any eligible near-regular word \(t\) is
\[
 \sum_{i=1}^{n}|x_i-y_i|,\qquad
 x_i=S_i-i/2-(K-k)/2,\qquad y_i=T_i-i/2.
\]
Here \(y_i=0\) at even prefixes and \(y_i\in\{-1/2,+1/2\}\) independently at each odd prefix. At those odd prefixes \(x_i\) is a nonzero half-integer. Its unique nearest allowed value is the endpoint \(y_i^*=\frac12\operatorname{sgn}(x_i)\), which lies between \(x_i\) and either possible \(y_i\). So there is an exact one-coordinate triangle equality at every prefix, and the sum gives the fixed-chart decomposition through the selected word.

Pass to the unmarked classes by minimizing over representatives of the chosen near-regular target. The same set of eligible target representatives is used for both distances starting at \(s\) and at its selected nearest word, because their weight parities coincide. Hence the additive term is unchanged by the minimization. This proves the gate identity, and also proves uniqueness and independence of the original choice of rotated chart. The initial distance is \((\sum_{i=1}^n|U_i|-k)/2\).

Any shortest path between two near-regular classes stays near-regular: applying the gate identity to an intermediate source on such a path would charge twice its distance to the locus otherwise. The gate map is nonexpansive by applying its two identities to crossed source and target and summing the triangle inequalities. On the locus itself the distance is the Hamming distance between pair bits minimized over signed rotations: the even prefixes cost zero and each odd mismatch costs one. Thus the Hamming quotient describes an isometric, geodesically convex locus, while the sign walk specifies which point of that locus an outside class projects to.

## Three archive prompts

- [Twisted Burnside in the tiling line metagraph](https://github.com/eliottcassidy2000/math/commit/b805877033388c502e3e472850b453f01ba1aa16): keep the signed rotation action rather than treating the pair bits as ordinary cyclic words.
- [Krawtchouk coordinates on the tournament hypercube](https://github.com/eliottcassidy2000/math/commit/300d9e95537457f7c752582a76e918bf7348f60d): identify the actual hypercube coordinates in the quotient before interpreting its metric.
- [Lonely Runner flag geometry](https://github.com/eliottcassidy2000/math/commit/d1b2aab2c0c944d3df3ce839417debc787c6d0bd): retain the marked coordinate tests rather than only the resulting scalar distance. This is an analogy, not a Lonely Runner implication.

The replay verifies the gate identity by breadth-first search for all 1,287 source/near-regular-target pairs through order 12.

```js
function check(n){
 const P=1<<n,k=n/2,bit=(s,i)=>s>>i&1;
 const rot=s=>(s>>>1)|((1-bit(s,0))<<(n-1));
 function can(s){let u=s;for(let i=0;i<2*n;i++,s=rot(s))u=Math.min(u,s);return u;}
 function pop(s){let v=0;for(;s;s&=s-1)v++;return v}
 function proj(s){if((pop(s)-k)&1)s=rot(s);
  let u=k-pop(s),t=0;for(let i=0;i<n;i+=2){
    u+=2*bit(s,i)-1;
    t|=1<<(u>0?i:i+1);
    u+=2*bit(s,i+1)-1;
  }return can(t);
 }
 function near(s){let u=k-pop(s);for(let i=0;i<n;i++){if(Math.abs(u)>1)return false;u+=2*bit(s,i)-1}return true}
 const C=Array.from({length:P},(_,s)=>can(s)),W=C.filter((c,s)=>c===s),
        T=W.filter(near),S=new Set(T);let checks=0;
 function bfs(s){
   const d=new Map([[s,0]]),q=[s];for(let i=0;i<q.length;i++){
     const u=q[i],Z=[];
     for(let j=0;j<n-1;j++)if(bit(u,j)!==bit(u,j+1))Z.push(u^(3<<j));
     if(bit(u,n-1)===bit(u,0))Z.push(u^1^(1<<(n-1)));
     for(const z of Z)if(!d.has(C[z])){d.set(C[z],d.get(u)+1);q.push(C[z]);}
   }return d;
 }
 const cache=new Map(T.map(t=>[t,bfs(t)]));
 for(const s of W){
   const z=proj(s);if(!S.has(z))throw Error('bad projection');
   const d=bfs(s);
   for(const t of T){if(d.get(t)!==d.get(z)+cache.get(z).get(t))throw Error([n,s,t,z]);checks++;}
 }
 return [n,W.length,T.length,checks];
}
for(let n=2;n<=12;n+=2)console.log(check(n));
```
