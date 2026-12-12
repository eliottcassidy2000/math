# Sharp quadratic and cubic stability for the even-cycle Marcus family

Extend [Nemenyi's phase-sensitive stability](https://github.com/eliottcassidy2000/math/commit/661419646a8f9312978be0ab85d6915d73972426), using its exact physical and packet norms. Keep that normalization: \(n=2h\), \(R=\operatorname{per}(A)/(2^h\operatorname{per}(G))\), and \(\delta=\sum_i d_i\), with \(d_i\) the probability of disagreeing with one marked alternating choice. Minimize over coefficients including their phases at fixed sufficiently small \(\delta\), for each fixed \(n\). Then
\[
\begin{array}{ll}
n=8:& \min R=1+\delta+\frac3{16}\delta^2+O(\delta^3),\\[2pt]
n\ge10:& \min R=1+\delta+\frac5{16}\delta^2+\frac{19}{256}\delta^3+o(\delta^3).
\end{array}
\]
In the first case put uniform leakage on one parity and use destructive phase. In the second, put proportions \(1/4,1/2,1/4\) on three consecutive vertices of one parity cycle. In particular the potentially intervening order \(\delta^{5/2}\) at length ten disappears after optimization. This concerns only the nearest-neighbor cycle family, not the unrestricted block-permanent conjecture.

## Recovering the quadratic form

Let \(x_i=d_i/\delta\). Ignore the constant-word interference temporarily. In the physical norm \(f\), the Bernoulli weight is \( (3/2)^{J_P+J_Q}\), counting directional changes within the two step-two cycles. In the packet norm \(g\) it is \(2^{D-h}\), where \(D\) counts double occupations on the original cycle. A single flip has weights \(3/2,1/2\). For two flips at distance two, the physical weight stays \(3/2\) (one run), whereas otherwise it is \(9/4\). The packet weight is \(1/2\) for adjacent flips and \(1/4\) otherwise. Taking the mixed differences, and then dividing \(f/g\), gives the phase-free coefficient of \(\delta^2\):
\[
Q(x)=\tfrac12-\tfrac34\sum_{\{i,j\}:\,\mathrm{dist}(i,j)=2}x_ix_j
                 -\tfrac14\sum_{\{i,j\}:\,\mathrm{dist}(i,j)=1}x_ix_j.
\]
For parity masses \(\alpha,\beta\), the original-cycle edge sum is at most \(\alpha\beta\). Each step-two cycle is triangle-free and its edge sum is at most a quarter of the squared mass: with total mass one, merge any two nonadjacent nonzero coordinates into whichever has larger neighbor mass until the support is a clique. Thus \(Q(x)\ge5/16+\alpha\beta/8\). For \(h\ge5\), equality at \(5/16\) forces all mass on one parity and maximizes the edge sum of that cycle. In positive support, each vertex must have neighbor mass \(1/2\) by differentiating the quadratic on its face. A full cycle with all entries positive would give \(2=h/2\), impossible. A path on four or more positive vertices cannot have this condition: the first endpoint forces its neighbor to have mass \(1/2\), and the third vertex then has strictly more than \(1/2\) on its neighbors. Each remaining positive component is an edge or three-vertex path, with mass exactly one there. Hence the maximizers are precisely a single edge or a three-vertex star, with half the mass on its center and half on the leaves. Here a zero leaf includes the edge case.

At \(h=4\) the phase term in \(f\) at degree two in \(\delta\) can be as low as \(-2\sum_{B=P,Q}\sqrt{\prod_{i\in B}x_i}\), with equality by choosing opposite constant-word phases in each class. The packet phase is higher order. On a four-cycle of masses \(x_1,\ldots,x_4\), its edge sum is \(E=(x_1+x_3)(x_2+x_4)\), and the square root of the product is at most \(E/4\). So the total negative correction accounts for at most \(5(\alpha^2+\beta^2)/16+\alpha\beta/4\), maximized at one parity. Equal masses on its four vertices attain \(5/16\) for that correction. This yields the first line.

## The cubic minimization, including the length-ten phase

For \(h\ge6\), all expansions through order three are uniform on the fixed compact probability simplex and phase torus. At \(h=6\) the leading physical phase is of order three, but its coefficient vanishes on the quadratic minimizers: their support has at most three sites. For \(h>6\) the phase is higher order. The packet phase is \(O(\delta^h)\) throughout. By compactness, a minimum of a uniform expansion \(\delta^2Q+\delta^3 C+o(\delta^3)\) has cubic coefficient \(\min_{Q=\min Q} C\); indeed minimizing sequences approach that face, and their quadratic debt is nonnegative.

At \(h=5\), the same argument works once we bound the physical order-\(5/2\) coefficient near the minimizing face by a constant times \(Q-5/16\). For the heavier parity, normalize its masses to one, and write them cyclically as \((a,b,u,w,v)\). Around a maximizer select a supported edge \(ab\); on a three-vertex path take the edge to the larger leaf. Then \(w=0\) and \(u+v\le1/4\) at the maximizer, and in a neighborhood we can use \(u+v\le1/3,\ w\le1/12\). Write \(A=a+u,\ B=b+v\). The exact edge deficit is
\[
\tfrac14-E=\tfrac14(A-B)^2+uv+w\bigl(\tfrac12-\tfrac14w-u-v\bigr).
\]
In this neighborhood it controls \(uv+w\), and therefore \(\sqrt{abuvw}\). Every maximizer has such a neighborhood. On the lighter parity the phase coefficient is bounded by a constant times its mass to power \(5/2\), which is likewise bounded by a constant times \(Q-5/16\). To see the latter controls both quantities, the quadratic bound above can retain the two parity edge deficits, giving \(Q-5/16\ge\alpha\beta/8+(3/4)(\alpha^2/4-E_P+\beta^2/4-E_Q)\). The order-\(5/2\) phase is thus absorbed by the nonnegative quadratic debt for small \(\delta\); outside a neighborhood of the quadratic minimizing face the positive quadratic gap already dominates. The cubic coefficient is again obtained by restricting to the minimizing face.

For a three-site supported star, put mass \(x=1/2\) at the center and \(y+z=1/2\) at its leaves. The packet norm without higher phases is exactly \(\prod_i(1-d_i/2)\) on one parity, so its second coefficient is \((xy+xz+yz)/4\) and third \(-xyz/8\). The third mixed coefficient in the physical norm is \(-xyz/4\): the two leaf-only flips make two runs, but both together with the center make only one. The cubic coefficient of the ratio is consequently
\[
\tfrac5{32}-\tfrac14(xy+xz+yz)-\tfrac18xyz
=\tfrac3{32}-\tfrac5{16}yz.
\]
The minimum is \(19/256\) at \(y=z=1/4\). This proof uses exact run weights; the coefficient checks below only audit the local sign and normalization.

~~~js
let checked=0;
for(const n of [8,10,12,14,16,18,20]){
 const h=n/2;
 function weight(S,physical) {
   const s=Array.from({length:n},(_,i)=>(i%2)^Number(S.includes(i)));
   const k=physical?2:1;
   const D=s.reduce((a,b,i)=>a+b*(1-s[(i+k)%n]),0);
   return physical?1.5**D:2**(D-h);
 }
 function diff(S,f) {
   return Array.from({length:1<<S.length},(_,m)=>{
     const T=S.filter((_,i)=>(m>>i)&1);
     return (-1)**(S.length-T.length)*weight(T,f);
   }).reduce((a,b)=>a+b,0);
 }
 for(let i=0;i<n;i++) for(let j=i+1;j<n;j++){
   const d=Math.min(j-i,n-j+i);
   if(diff([i,j],true)-diff([i,j],false)!==(d===2?-0.75:d===1?-0.25:0))
      throw Error("quadratic sign");
   checked++;
 }
 if(diff([0,2,4],true)!==-1/4 || diff([0,2,4],false)!==-1/8)
    throw Error("cubic sign");
 checked++;
}
console.log(checked); // 700
~~~
