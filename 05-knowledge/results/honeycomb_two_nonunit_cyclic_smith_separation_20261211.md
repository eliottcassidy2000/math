# The integral Smith jump when two nonunit shifts separate

Keep the honeycomb lengths $a,b,c$ and its weighted triangle companion. Suppose $a$ is a $p$-unit and both $b,c$ are multiples of $p$. Take the cyclic tower $C_{p^k}$ with shifts $u=dv,v$, where $v$ generates and $d\ne1$ is held fixed. Put $s=v_p(d-1)$, $n=p^s$, and $r=2n-1$. The exceptional direction $u-v$, carrying the triangular weight $a$, first becomes nontrivial at level $s+1$.

**Odd $p$:** compute the two exponent multisets at the collapsed order $n$, pad each on the left with zeros to length $r$, and add $k-s$ to every entry. This gives the entire positive $p$-primary Smith exponent list on each graph for every $k>s$.

**At $p=2$:** use the first separated level $s+1$ as the seed. Its two positive lists have length $r$. Every exponent increases by one per level thereafter. The first separated dyadic seed is not classified by this note.

For example with $p=5,(a,b,c)=(1,5,5),d=6$, the level-five honeycomb starts with six exponents one; the triangle starts with $1,1,1,2$. At period 25 the honeycomb has three exponents one and six exponents two; the triangle has five ones, three twos, and one three. Both then shift uniformly. This extends the mod-$p$ two-nonunit comparison to all integral depths at odd primes, with an explicit sharp transition level.

## Collapsed seed

For each $j\le s$, set $m=p^j$, $w=v_p(b+c)$, $g=v_p(b)$, and $q=v_p(ab+bc+ca)$. At $m=1$, the seed lists are $q$ on the honeycomb and empty on the triangle. For $m\ge2$, the triangle is the $m$-cycle with edge weight $b+c$, giving $w$ repeated $m-2$ times and $w+j$ once. The honeycomb list is
$$
 e_1,\ e_2-e_1,\ \underbrace{w,\ldots,w}_{m-2},\ w+j+q-e_2,\qquad
 e_1=\min(w,g,j),\qquad e_2=\min(2w,2g,w+j).
$$
Lists are multisets and zero entries can be removed before padding. The formula is the $p$-valuation of [Gauss's coincident-shift integral necklace Smith form](gauss_honeycomb_coincident_shift_integral_necklace_smith_20261211.md): the $m$ local cycles have squared length $b+c$, their overlap with the global cycle is $b$, and its squared length is $m(a+b)$. The resulting arrowhead matrix splits off $m-2$ copies of $b+c$. The rest has entry-gcd $\gcd(b+c,b,m(a+b))$, two-minor gcd $\gcd((b+c)^2,(b+c)b,(b+c)m(a+b),b^2)$, and determinant $(b+c)mQ$ with $Q=ab+bc+ca$.

## Why one more digit adds one to every slot

Use [Hardy's integral current presentation](https://github.com/eliottcassidy2000/math/commit/38da3c411fc9ca385953af479266c9350987fb1f) over $\Lambda=\mathbb Z_p[[Y]]$, $V=1+Y$, substituting $U=V^d$. The determinant of the honeycomb presentation is exactly the triangular scalar
$$
 D=a(2-V^{d-1}-V^{1-d})+b(2-V-V^{-1})+c(2-V^d-V^{-d}).
$$
Modulo $p$, its exact order at $Y=0$ is $\nu=2p^s$: $V^{d-1}-1$ has order $p^s$ by Frobenius, and the surviving summand is its square times a unit. Both universal cokernels are free $\mathbb Z_p$-lattices of rank $\nu$, by division by the distinguished determinant and injectivity of each presentation modulo $p$. More explicitly, the adjugate annihilates the cokernel by $D$, whose reduction is a unit times $Y^\nu$; reducing a relation $p z=Mx$ shows $x$ is divisible by $p$, so there is no $p$-torsion. In particular both lattices modulo $p$ are killed by $Y^\nu$. The full finite-period cokernel is the quotient by $F_k=V^{p^k}-1$, with free rank one and finite torsion.

On each lattice $F_{k+1}=\Phi_{p^{k+1}}(V)F_k$, and the multiplier is divisible by $p$ when $p$ is odd and $k\ge s$: modulo $p$, it is $F_k^{p-1}$, while $F_k^2=0$ already. When $p=2$ and $k\ge s+1$, $F_k=0\bmod2$ itself. To prove that the multiplier divided by $p$ is an automorphism on the saturated image of $F_k$, compare the **orders**, not just the ranks.

At a primitive $p^{k+1}$-th root $\zeta$, write $e=(p-1)p^k$. The leading unit of $D$ has degree $\nu$; its constant and linear terms are zero, and its coefficients in degrees $2,\ldots,\nu-1$ are multiples of $p$. In the stated ranges $e+2>\nu$. Thus the degree-$\nu$ term is uniquely dominant at $Y=\zeta-1$, and $v_p(D(\zeta))=\nu/e$. The new primitive orbit contributes $\nu$ to the tree-order valuation; the period factor in the matrix-tree formula costs one. The triangular torsion order therefore grows by $p^{\nu-1}$ each step. The honeycomb order has the same ratio by [Fermat's tree identity](fermat_honeycomb_triangle_p_primary_localization_20261211.md), since its constant factor $Q$ does not depend on the period.

The rational images of $F_k,F_{k+1}$ have the same dimension $\nu-1$ and one lies in the other, so their saturated integral image $I$ is common. The multiplier divided by $p$ is integral and preserves $I$. Index growth $p^{\nu-1}$ forces its determinant on $I$ to be a unit. Consequently the inclusion of $F_{k+1}$'s image in $I$ has the same Smith exponents as $pF_k$'s image: all $\nu-1$ slots grow by one, whether previously positive or zero. At the first separated dyadic level all slots are positive because $F_{s+1}=0\bmod2$; no formula for that seed was needed.

## Replay

The script checks 388 lists via the mixed current matrix and the reduced triangular Laplacian, at $p=2,3,5,7$, with different lengths, skew lifts and transition levels. It computes the dyadic seed directly and then tests the shift law independently.

```js
function vp(x,p){let a=0;while(x%p===0){x/=p;a++}return a}
function lag(n,E){
  const A=Array.from({length:n-1},()=>Array(n-1).fill(0));
  for(const [i,j,w] of E)if(i!==j){
    if(i<n-1)A[i][i]+=w;if(j<n-1)A[j][j]+=w;
    if(i<n-1&&j<n-1){A[i][j]-=w;A[j][i]-=w}
  }return A;
}
function smithP(A,p,d){
  let m=p**d;
  const mod=x=>((x%m)+m)%m;
  A=A.map(row=>row.map(mod)); const out=[];const n=A.length;
  function inv(x){
    let [a,b,u,v]=[m,x,0,1];
    while(b){const q=Math.floor(a/b);[a,b,u,v]=[b,a%b,v,u-q*v]}
    if(a!==1)throw Error('nonunit pivot');
    return mod(u);
  }
  let i=0,e=0;
  while(i<n){
    let x=i,y=i;
    scan: for(x=i;x<n;x++)for(y=i;y<n;y++)if(A[x][y]%p)break scan;
    if(x===n){
      for(let j=i;j<n;j++)for(let k=i;k<n;k++)A[j][k]/=p;
      m/=p;e++;if(m===1)throw Error('insufficient precision');
      continue;
    }
    [A[i],A[x]]=[A[x],A[i]];
    for(let j=i;j<n;j++)[A[j][i],A[j][y]]=[A[j][y],A[j][i]];
    const d=inv(A[i][i]);
    for(let j=i+1;j<n;j++){
      if(!A[j][i])continue;
      const q=mod(A[j][i]*d);
      for(let k=i+1;k<n;k++)A[j][k]=mod(A[j][k]-q*A[i][k]);
      A[j][i]=0;
    }
    if(e)out.push(e);
    i++;
  }return out;
}

function critical(p,k,a,b,c,d){
  const n=p**k, E=[], A=Array.from({length:3*n},()=>Array(3*n).fill(0));
  const sh=(i,e)=>(i+e)%n, mix=(i,j,x)=>{A[i][j]+=x;A[j][i]+=x};
  for(let i=0;i<n;i++){
    mix(i,n+i,1);mix(sh(i,d),n+i,-1);
    mix(i,2*n+i,1);mix(sh(i,1),2*n+i,-1);
    A[n+i][n+i]-=a+b;A[2*n+i][2*n+i]-=a+c;mix(n+i,2*n+i,-a);
    E.push([i,sh(i,d+n-1),a],[i,sh(i,1),b],[i,sh(i,d),c]);
  }
  const prec=k+vp(a*b+b*c+c*a,p)+vp(b+c,p)+3;
  A.splice(n-1,1);for(const row of A)row.splice(n-1,1);
  return [smithP(A,p,prec),smithP(lag(n,E),p,prec)];
}
function seed(p,k,a,b,c){
  const n=p**k,q=vp(a*b+b*c+c*a,p),w=vp(b+c,p),g=vp(b,p);
  if(n===1)return [[q],[]];
  const e=Math.min(w,g,k),t=Math.min(2*w,2*g,w+k);
  const h=[e,t-e,...Array(n-2).fill(w),w+k+q-t].filter(Boolean).sort((x,y)=>x-y);
  const z=[...Array(n-2).fill(w),w+k];
  return [h,z];
}
const lift=(s,d,m)=>[...Array(m-s.length).fill(0),...s].map(x=>x+d);
let checks=0;
for(const [p,a,b,c,maxS,maxK] of [[2,1,2,2,2,5],[2,3,2,6,2,5],[3,1,3,3,2,4],
          [3,2,3,6,2,4],[3,1,3,15,2,4],[5,1,5,5,1,3],[5,2,5,20,1,3],[7,1,7,14,1,2]]){
  for(let s=0;s<=maxS;s++)for(const u of [1,p-1]){
    const d=1+u*p**s, b0=s+(p===2),r=2*p**s-1;
    const base=p===2?critical(p,b0,a,b,c,d):seed(p,b0,a,b,c);
    for(let k=0;k<=maxK;k++){
      const val=critical(p,k,a,b,c,d);
      if(k>s&&k<=b0)continue;
      const ans=k<=s?seed(p,k,a,b,c):base.map(z=>lift(z,k-b0,r));
      if(String(val)!==String(ans))throw Error([p,a,b,c,s,d,k,val,ans]);
      checks+=2;
    }
  }
}
console.log({checks});
```
