# Unequal prime-slab products strengthen the shallow ternary branch

December 10, 2026. Apply unequal weights to the [cross-leaf survival product](https://github.com/eliottcassidy2000/math/commit/2c8183c1082dee469d92a5f6dea02198425ce25a), keeping the [macroblock allocation](erdos7_shallow_ternary_full_slab_allocation_20261210.md). In a hypothetical distinct odd cover of ternary depth at most two, the lower bounds on distinct repeating cofactors are now \(14,18,40,52\) for \(5,6,8,9\) live leaves, respectively. If cofactor 5 does not repeat, they are \(20,26,57,76\). The cases with all blocks full keep the previous bounds.

## Unequal weights and four placements

With five or eight live leaves exactly one mod-three block has two live leaves and the other blocks are full. Give each leaf in a full block weight \(u>0\), and each leaf in the short block weight \(v>0\), with total weight \(T=(\nu-2)u+2v\). Raise each leaf's survival inequality to its weight, multiply them and apply weighted AM–GM to the composite charges. A cofactor can contribute only the live leaves of one block plus one additional leaf, allowing overlap. For a prime weight \(w\), its factor is therefore bounded below by the minimum of
\[
 (1-2w)^u(1-w)^{2u},\quad
 (1-2w)^v(1-w)^v,\quad
 (1-w)^{3u+v},\quad
 (1-w)^{u+2v}.
\]
The first two are the maximal ways to double in a full or short block; the last two place the later leaf in the other block type. Crossing between two full blocks gives \((1-w)^{4u}\), which is no smaller than the first expression. Smaller activity patterns are covered because dropping a label cannot decrease the factor. A composite cofactor contributes at most \(B w\) to the weighted sum of charges with \(B=\max(4u,3v,3u+v,u+2v)\).

If there are \(a\) prime and \(R-a\) composite repeating cofactors, the product of the \(a\) smallest permitted prime factors must be \(<(537/2000 + (B/T)\sum w(c_j))^T\), using the \(R-a\) largest composite weights \(w(c_j)\). Both worst choices correspond to the largest weights of their type. For \((\nu,u,v)=(5,3,4)\), the first not excluded budgets are 14 with prime counts 6 through 9, or 20 with prime counts 10 and 11 if 5 is excluded. For \((8,4,5)\), they are 40 with prime counts 14 through 23, or 57 with prime counts 23 through 29 if 5 is excluded. Coefficients at different cofactors are still allowed to optimize independently, so these are necessary conditions and not realizations.

## Rational replay

Use the same sorted banks and verified tail bound as in the linked unweighted proof. With the rational helpers and sorted arrays there, the weighted finite test is:
~~~js
function weightedLimits(bank, nu, u, v, R) {
 const T=(nu-2)*u+2*v, B=Math.max(4*u,3*v,3*u+v,u+2*v);
 const PP=[f(1)], CC=[f(0)], comp=x=>sub(f(1),x);
 for(let i=0;i<R;i++){
  const w=bank[i].w, a=comp(w), b=comp(mul(f(2),w));
  const opts=[mul(pow(b,u),pow(a,2*u)),mul(pow(b,v),pow(a,v)),
              pow(a,3*u+v),pow(a,2*v+u)];
  const val=opts.reduce((t,s)=>cmp(t,s)>0n?s:t);
  PP.push(mul(PP[i],val));
  CC.push(add(CC[i],mul(f(B,T),cs[i].w)));
 }
 return Array.from({length:R+1},(_,i)=>i)
             .filter(i=>cmp(PP[i],pow(add(f(537,2000),CC[R-i]),T))<0n);
}
function firstWeighted(bank, nu, u, v){
 for(let R=0;R<=80;R++){
  const a=weightedLimits(bank,nu,u,v,R);
  if(a.length)return [R,a];
 }
 throw Error('budget not found');
}
for(const [nu,u,v] of [[5,3,4],[8,4,5]])
 console.log(nu,firstWeighted(ps,nu,u,v),
                firstWeighted(ps.filter(z=>z.q!==5),nu,u,v));
~~~
