# A terminal factor that completes after one step for every multiplicity

The [first complete ninth rung](https://github.com/eliottcassidy2000/math/blob/cee0f5180014ca575e3cc53507d0659758234a72/research/lagrange-ternary-wreath-first-complete-ninth-rung.md) uses the last unfinished factor with three named columns. The same mechanism completes a family of ordinary automorphism towers at the *next* step for every positive number of columns, including both small cases 1 and 2. This is an extension of the terminal factor, not a new family of tournament seeds with nine-rung towers.

Let U=F2³, G=GL(U), W=F2^m, and E_m=(U⊗W)⋊G for m≥1, with G acting only on U. Write Z=Z¹(G,U), given its conjugation action on cocycles. Then E_m is centerless but incomplete, and
```
Aut(E_m) = F_m = (Z⊗W)⋊(G×GL(W)),
|F_m|=2^(4m)·168·|GL_m(2)|.
```
Every F_m is complete. At m=3 this recovers the unfinished factor in the tournament proof; at m=1 the order is 2688.

**The first step.** In E_m the additive kernel is the 2-core (largest normal 2-subgroup), hence characteristic. An automorphism on the quotient can lift only if it preserves the isomorphism type of U^m, and U is simple; it must therefore preserve U itself. Any quotient automorphism intertwining the natural module of a full linear group is inner, by the intertwining matrix. After removing that inner action, equivariant maps act as GL(W), and changing the complement is exactly a cocycle in Z⊗W. The six-bit replay below finds dim Z=4. Principal cocycles form a three-dimensional G-module isomorphic to U. The formula a·f(x)=f(x)+(x−1)f(a) shows that Z has no fixed vectors, that Z/U is trivial, and that [G,Z]=U. In particular it is nonsplit. Its endomorphism ring is F2: commuting endomorphisms are scalar on each simple composition factor; unequal scalars split the extension, and an endomorphism zero on both factors must be a map from the trivial quotient into U, hence zero. This also proves incomplete at the start: there are nonprincipal cocycles on E_m for every m≥1.

**No quotient switching at the second step.** In F_m the additive kernel is again the 2-core (GL_2(2)=S3 has trivial 2-core as well). If m≥4 the two simple quotient factors have different orders. For m=2 the G factor is distinguished as the eventual derived subgroup of G×S3 and the S3 factor as its centralizer. For m=3 the two abstractly identical factors act differently: taking coinvariants by the G-factor leaves W, while taking them by GL(W) leaves zero. An automorphism respecting those factors and compatible with the module must preserve U on the first side (its only nontrivial simple composition-factor type) and W on the other. Therefore it is inner on each side, again by the natural intertwining matrices. For m=1 there is only G, with the same argument. The invertible equivariant kernel maps are just scalars: first commute with GL(W), whose natural module has endomorphism algebra F2, then with G on Z. Over F2 the only invertible scalar is 1.

**No outer cocycles.** For m≥2 a complement-change cocycle restricts on GL(W) to a class in Z⊗H¹(GL(W),W). That class must be fixed by G because the two factors commute; there are no such fixed vectors since Z^G=0. Subtract a principal cocycle; the remaining values on G must be fixed by GL(W), thus are zero as well. For m=1 the second factor is trivial, so that argument does not apply. The additional replay below directly checks |Z¹(G,Z)|=16. Since Z^G=0, exactly 16 principal cocycles already account for all of them. Both cases are centerless: the quotient is centerless and no nonzero kernel vector is invariant under G. This finishes ordinary completeness.

## Two-generator replay, including the singleton column

Represent f∈Z by its two three-bit generator values, packed into a six-bit word; its dimension is four. Enumerate the two possible generator values for a cocycle valued in Z from its sixteen actual words. In either module, breadth-first propagation around the finite Cayley graph enforces every return-edge relation, which is necessary and sufficient by induction on words.
```js
function check(){
const id=0b100010001, act=(A,x)=>[0,1,2].reduce((r,i)=>x>>i&1?r^((A>>(3*i))&7):r,0);
const comp=(A,B)=>[0,1,2].reduce((r,i)=>r|(act(A,(B>>(3*i))&7)<<(3*i)),0);
const g=[98,id^8];
function extend(M,params){
 const v=new Map([[id,0]]),q=[id];
 for(let i=0;i<q.length;i++)for(let j=0;j<2;j++){
 const a=q[i],b=comp(g[j],a),w=params[j]^M(j,v.get(a));
 if(!v.has(b)){v.set(b,w);q.push(b)}else if(v.get(b)!==w)return null;
 }
 if(q.length!==168)throw Error(q.length);
 return v;
}
const coc=[];for(let p=0;p<64;p++){const e=extend((j,x)=>act(g[j],x),[p&7,p>>3]);if(e)coc.push(p);}
const actionZ=(j,p)=>{const d=(p>>(3*j))&7;return p^(act(g[0],d)^d)^((act(g[1],d)^d)<<3)};
if(coc.length!==16||!coc.every(p=>g.every((_,j)=>coc.includes(actionZ(j,p)))))throw Error("Z");
let count=0;for(let p of coc)for(let q of coc)if(extend(actionZ,[p,q]))count++;
return {coc,count};
}
const out=check();
if(out.coc.length!==16||out.count!==16)throw Error("cocycles");
```
