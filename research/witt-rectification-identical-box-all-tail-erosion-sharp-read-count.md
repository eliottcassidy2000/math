# Both Witt slot caps at all tail orders: identical boxes

The [one-axis pencil rule](https://github.com/eliottcassidy2000/math/blob/cad1e6a5d60f081b40f7a90552f8e13f26983e53/research/witt-one-axis-all-tail-rectification-pencil-exact-overlap.md) allowed every tail power but kept one slot ceiling. Both slots admit an exact all-tail formula when the ceiling rectangle is the same in all translated views and enough distinct views are available.

Let x,y have weight one, A,B weight p, and consider fixed total weight D and total tail degree ≤m. Shift A↦A+λF(x,y), B↦B+λF(y,x), where F is homogeneous of weight p and its largest y exponent is d>0. The original named rectangle is described by an interval [L,U] of first-slot weights. Demand that the same [L,U] hold in every selected λ chart. For m+1 or more distinct λ, the exact surviving basis is:
```
x^a y^b A^i B^j  with total weight D, i+j≤m,
and L+di ≤ a+pi ≤ U−dj.
```
The formula holds in every characteristic, provided that the field contains the stated number of distinct values. It also holds for formal λ. For example at p=5,d=2,total weight 20, [L,U]=[6,14], and m=4, the 57 original directions reduce to 45.

## Proof

Write P in its original named monomial basis, grouped by the exponents (i,j) of A,B. The bad-slot coefficient after translation is polynomial in λ of degree at most m. Therefore enough views force it to vanish separately at each power of λ. The order-zero equation is the original slot condition.

Induct on the λ order k. Track separately left and right bounds on every occupied weight r of the A^i B^j coefficient. For each a<k with binom(i,a) nonzero, previous equations force r≥L+da; for each b<k with binom(j,b) nonzero they force r≤U−db. In the order-k coefficient, a term replacing a copies of A and b copies of B with a+b=k moves first-slot weight by at least −da and at most db. Thus, if it has a<k, it cannot spill left (or its binomial coefficient is zero). For each fixed resulting tail monomial only one source can replace exactly k copies of A and none of B. Its minimal weight is attained by the leading extreme of F^k times the minimal weight of the source coefficient. This forces r≥L+dk for that source if binom(i,k) is nonzero. Reversing left and right gives r≤U−dk for pure B replacements. Eventually k=i and k=j occur, with binomial coefficient one even in positive characteristic. This proves necessity. Each monomial in the displayed set plainly satisfies every shift, proving sufficiency.

## The observation count is sharp

Choose any m tested λ values and let P be the product of A−λF over those values. Choose D=mp and the fixed interval [m(p−d)+d,mp]. In each tested frame at least one A factor remains and all first-slot weights fit. At any untested value the pure head coefficient is a nonzero multiple of F^m, whose smallest first-slot weight m(p−d) lies outside the interval. Hence no universal choice of m views suffices. At m=p in F_p this same example is the invariant A^p−F^(p−1)A: it passes every rational view while failing the formal pencil. Thus the field-size limitation is real.

## Exact replay

```js
function count(p,d,D,m,L,U){
 const mod=x=>(x%p+p)%p, J=D+1;
 const add=(M,k,a)=>{const c=mod((M.get(k)||0)+a);if(c)M.set(k,c);else M.delete(k)};
 const mul=(P,Q)=>{const R=new Map;for(const[i,a]of P)for(const[j,b]of Q)add(R,i+j,a*b);return R;};
 let F=new Map,G=new Map;for(let r=0;r<=d;r++){F.set(p-r,r+1);G.set(r,r+1);}
 const ff=[new Map([[0,1]])],gg=[new Map([[0,1]])];
 for(let i=1;i<=m;i++){ff.push(mul(ff.at(-1),F));gg.push(mul(gg.at(-1),G));}
 const C=(n,k)=>{let c=1;for(let r=1;r<=k;r++)c=c*(n-r+1)/r;return c;};
 const inv=Array.from({length:p},(_,i)=>Array.from({length:p},(_,j)=>j).find(j=>mod(i*j)===1));
 let n=0,want=0;const piv=new Map;
 for(let i=0;i<=m;i++)for(let j=0;j<=m-i;j++)for(let a=0;a+p*(i+j)<=D;a++){
 const r=a+p*i;if(r<L||r>U)continue;n++;if(r>=L+d*i&&r<=U-d*j)want++;
 const P=new Map;
 for(let ka=0;ka<=i;ka++)for(let kb=0;kb<=j;kb++)for(const [x,v]of mul(ff[ka],gg[kb])){
  const s=a+x+p*(i-ka);if(s>=L&&s<=U)continue;
  add(P,(a+x)+J*((i-ka)+J*((j-kb)+J*(ka+kb))),v*C(i,ka)*C(j,kb));
 }
 while(P.size){const a=Math.min(...P.keys()),v=P.get(a),old=piv.get(a);if(!old){piv.set(a,P);break;}for(const[b,w]of old)add(P,b,-v*w*inv[old.get(a)]);}
 }
 return [want,n-piv.size,n];
}
let checks=0;
for(const[p,d]of [[5,2],[7,2],[11,4]])
 for(let D=0;D<=3*p;D++)for(let t=0;t<16;t++){
 const L=(D+5*t)%(D+1),U=L+(11*t+D)%(D+1-L),m=t%(p+2);
 const [a,b]=count(p,d,D,m,L,U);
 if(a!==b)throw Error([p,d,D,m,L,U,a,b]);
 checks++;
}
console.log(checks); // 1152
```

This is a shared physical rectangle under first-tail transport, not the original vanishing certificate. Varying the rectangle by view at higher tail order is a different problem.
