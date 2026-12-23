# Complete binary census of regular primitive-blind nine-tournaments

The [first gray obstruction at n=9](https://github.com/eliottcassidy2000/math/commit/d6e9dfbd66ba1628dcf94a00d66e4e77863b0b1d) admits a stronger binary theorem: **every binary regular primitive-blind tournament in that edge chart is invariant under vertex translation by 3**, and there are exactly 448 labeled masks. This is much sharper than the existence of a denominator42 vertex.

Proof. Write x_(v,d), v∈Z/9, d=1,2,3,4. The harmonic condition splits the 36 clock into six 2×3 additive rectangles as before. Each corresponds to one v residue i mod3 and one distance parity (odd d1,3 or even d2,4), since CRT fibers t mod6 fix v mod3 and d−1 mod2. Additivity determines that x_(v,1)−x_(v,3) is constant as v varies within a residue class mod3, and likewise x_(v,2)−x_(v,4). Let ζ primitive ninth root and X_d=Σ_v x_(v,d)ζ^v. The constant differences therefore vanish at ζ, yielding X1=X3 and X2=X4. Weighted regularity summed against ζ^v gives
(2−ζ−ζ³)X1+(2−ζ²−ζ⁴)X2=0.
Divide by 1−ζ to obtain
(2+ζ+ζ²)X1+(2+2ζ+ζ²+ζ³)X2=0.

Binary rows impose a very small exact algebraic bank for each X_d. Reducing mod Φ9=1+ζ³+ζ⁶, its coefficient vector in powers 0..5 is (a0,a1,a2,b0,b1,b2), where each (a_i,b_i) is (x_i−x_(i+6),x_(i+3)−x_(i+6)) and hence one of seven pairs:
(0,0),(1,0),(0,1),(1,1),(−1,0),(0,−1),(−1,−1).
There are 343 possible vectors. The two multiplied banks under 2+ζ+ζ² and −(2+2ζ+ζ²+ζ³) intersect **only at zero**, by this exact integer replay:

```js
let pairs=[[0,0],[1,0],[0,1],[1,1],[-1,0],[0,-1],[-1,-1]],V=[];
for(let a of pairs)for(let b of pairs)for(let c of pairs)
 V.push([a[0],b[0],c[0],a[1],b[1],c[1]]);
function mult(v,w){
 let t=Array(v.length+w.length-1).fill(0);
 for(let i=0;i<v.length;i++)for(let j=0;j<w.length;j++)t[i+j]+=v[i]*w[j];
 for(let j=t.length-1;j>=6;j--){let x=t[j];t[j]=0;t[j-3]-=x;t[j-6]-=x}
 return t.slice(0,6).join(",");
}
let A=new Map(V.map(v=>[mult(v,[2,1,1]),v])),I=[];
for(let v of V){let k=mult(v,[-2,-2,-1,-1]);if(A.has(k))I.push([A.get(k),v])}
if(V.length!==343||A.size!==343||I.length!==1||I[0].flat().some(x=>x!==0))throw Error("replay");
```

Thus all X_d vanish at primitive ninth root, forcing each degree column constant on the three translates v,v+3,v+6 by prime-power cyclotomic rigidity. Conversely any such mask is primitive-blind at order36 (translation by3 is t→t+12, generating a length-three sum of 36th roots). It remains to count its score conditions on i=v mod3. Put a_i=x_(i,1)+x_(i,4), b_i=x_(i,2). Distance3 makes no contribution to a score difference, so its three independent bits are free. Regularity reduces to a_i−a_(i−1)+b_i−b_(i+1)=0, equivalently a_i−b_(i+1)=c independent of i. The four possible c=−1,0,1,2 have respectively 1,3,3,1 choices per residue: for b_(i+1)∈{0,1}, the binary pair summing to a_i=b_(i+1)+c has multiplicity binom(2,a_i). These choices are independent across i. Total 2³(1³+3³+3³+1³)=448.

Independent direct enumeration of 10 possible binary additive masks per CRT fiber via two meet-in-middle banks of 1000 assignments matched 448 regular masks. Translation by3 fixes all; translation by1 or2 fixes exactly16 (the fully circulant choices of four distance bits). No translation combined with global converse fixes a mask, since the translation group has odd order. Thus the subgroup C9×C2 (translation plus converse) yields exactly 80 orbits: eight of size2 (fully circulant pairs) and 72 of size6. These are not claimed to be full tournament isomorphism classes.

The exact binary bank lies entirely in the period-three subspace, while the weighted denominator42 vertex violates it. Hence regularity plus a single rational harmonic realizes a genuine extra recursive symmetry for binary edges that disappears for weighted edges.

Roots: earlier nine-clock partner persistence, 36-element monodromy, and ternary carry/fiber decoding. The 343 bank is seven possibilities cubed, not an assumed independent prime factor model. This exact A000568-adjacent constrained enumeration is not a general count of tournaments or proof of Andrica.
