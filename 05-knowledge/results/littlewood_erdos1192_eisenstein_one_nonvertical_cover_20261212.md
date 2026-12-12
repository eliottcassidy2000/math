# One nonvertical shift completes an Eisenstein cubic menu

Let $S$ be the [Eisenstein-weighted cubic entry](https://github.com/eliottcassidy2000/math/commit/a453dc1c4c99218ab63933839905a08353c9a407) over a split prime field $\mathbb F_p$, $p\equiv1\bmod3$. There are menus covering the **entire** finite cube with
\[
 \frac{2}{\log 3}\log p+O(1)
\]
translates, all vertical except for the single specified translate $S+(0,1,0)$. One nonvertical move is necessary for any logarithmic-size menu. The improvement over a direct three-coordinate union bound is that the tested good vertical slices have at most $p-1$ genuinely different profiles, not $p^2$. The conclusion is modular, with a distinguished prime-dependent cubic entry; it does not give the asymptotic integer basis in [Erdős #1192](https://conjectures.io/problems/erdos1192-erdos-1192).

## A vertical menu need only cover a two-dimensional type space

Recall the split conic coordinates $c=s/3$, $d=(t-3c^2)/6$. On a slice with $A=9c\ne0$, $B=9d(c^2+d)\ne0$, the image is $A u^2+B/u$ for nonzero $u$. Set $u=B r$ to obtain exactly
\[
 T_g=\{g r^2+1/r:r\in\mathbb F_p^\times\},\qquad
 g=AB^2\in\mathbb F_p^\times .
\]
Thus the possible pairs of profile and target height are $(g,w)$ in a universe of at most $p(p-1)$ elements. The previously proved finite-field $S_3$ count gives $|T_g|/p=2/3+O(p^{-1/2})$ uniformly in nonzero $g$; alternatively the three critical points satisfy $2gr^3=1$, so the same branch check and bounded-genus count apply directly.

The remaining slices are explicit.
- If $d=0$ and $c\ne0$, the $v$-axis gives all $w$.
- If $c=0$ and $d\ne0$, the image is $\mathbb F_p^\times$.
- If $c,d\ne0$ but $c^2+d=0$, the image is one of the two nonzero square classes: $w=9c u^2$.
- If $c=d=0$, the image is $\{0\}$.

Include vertical shift zero, and pick $m$ further vertical shifts independently uniformly. Good profile types each miss with probability at most $(1/3+O(p^{-1/2}))^m$. The two square-class types give at most $2p$ tests whose miss probability is $((p+1)/(2p))^m$. For $m=\lceil2\log p/\log3\rceil+C$ with a fixed sufficiently large $C$, the sum of these bounds is less than one: the good contribution is $O(3^{-C})$ and the square contribution is $O(p^{1-2\log2/\log3})=o(1)$. A successful choice exists. Equivalently use conditional expectation over this smaller type universe: after each selected shift, sum each currently uncovered type's miss probability raised to the number of remaining random draws, and choose a shift which does not increase that potential. Exact probabilities are computable by enumerating the $T_g$. Duplicate shifts may be discarded. At least two distinct vertical shifts are available (add one if needed), which covers the $\mathbb F_p^\times$ slices.

The origin line $(s,t)=(0,0)$ is the only line not yet handled. The translate $(0,1,0)$ reads it from $(s,t)=(0,-1)$, which has image $\mathbb F_p^\times$. Vertical shift zero already covers its $w=0$ point. Conversely a purely vertical menu meets this line only at its own set of shifts, so would need all $p$ of them. That proves the one-nonvertical optimality assertion; it does not say the logarithmic constant is optimal.

## Exact replay

The conditional-expectation construction below checks coverage directly against the original three-input map in five split prime fields. The returned arrays are the vertical shifts, to which $(0,1,0)$ is added.

~~~js
const output=[];
for(const p of [7,13,19,31,37]){
 const mod=x=>(x%p+p)%p;
 const inv=x=>{for(let j=1;j<p;j++)if(mod(x*j)===1)return j;throw Error("inverse");};
 const omega=Array.from({length:p},(_,j)=>j).find(j=>j>1&&mod(j*j+j+1)===0);
 const types=[];
 for(let g=1;g<p;g++)
  types.push(new Set(Array.from({length:p-1},(_,r)=>mod(g*(r+1)**2+inv(r+1)))));
 const squares=new Set(Array.from({length:p-1},(_,r)=>mod((r+1)**2)));
 const ns=Array.from({length:p-1},(_,r)=>r+1).find(r=>!squares.has(r));
 types.push(squares,new Set([...squares].map(x=>mod(ns*x))));
 let uncovered=types.flatMap((T,i)=>Array.from({length:p},(_,w)=>[i,w])).filter(([i,w])=>!types[i].has(w));
 const shifts=[0], C=4, target=Math.ceil(2*Math.log(p)/Math.log(3))+C;
 for(let j=1;j<target&&uncovered.length;j++){
  let best=Infinity,pick=0;
  for(let h=0;h<p;h++){
   let cost=0;
   for(const [i,w] of uncovered)if(!types[i].has(mod(w-h)))cost+=(1-types[i].size/p)**(target-j-1);
   if(cost<best){best=cost;pick=h;}
  }
  shifts.push(pick);uncovered=uncovered.filter(([i,w])=>!types[i].has(mod(w-pick)));
 }
 if(uncovered.length)throw Error("profile cover");
 const idx=(s,t,w)=>(s*p+t)*p+w, present=new Uint8Array(p**3);
 for(let x=0;x<p;x++)for(let y=0;y<p;y++)for(let z=0;z<p;z++)
  present[idx(mod(x+y+z),mod(x*x+y*y+z*z),mod(x**3+omega*y**3+omega**2*z**3))]=1;
 for(let s=0;s<p;s++)for(let t=0;t<p;t++)for(let w=0;w<p;w++){
  if(!present[idx(s,mod(t-1),w)]&&!shifts.some(h=>present[idx(s,t,mod(w-h))]))throw Error("full cover");
 }
 output.push([p,shifts,p**3]);
}
return output;
~~~
