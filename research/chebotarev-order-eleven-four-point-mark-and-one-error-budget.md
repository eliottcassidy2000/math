# A four-point marked Frobenius read, with exact one-error budgets

The [order-eleven cyclic descent ledger](https://github.com/eliottcassidy2000/absolute-shtuka/blob/5c89cc43f41d710386989124777aada4ac4742ec/research/chebotarev-order-eleven-psl2-23-89-exact-cyclic-ledger.md) shows that ordinary splitting types cannot distinguish the five inverse classes in PSL₂(23) or PSL₂(89). This identifies a positive, coordinate-invariant replacement. The model supplies consecutive named points of an orbit of the relevant Frobenius element or its power, not just its permutation's orbit lengths. It does not construct this marked observation from a black-box list of local factor degrees. The atlas distinction is [marked path vs exact trace](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md), A08/B04.

## Four points suffice, and three do not

In either field, a split element of order 11 is conjugate to multiplication by a number u of order 11, and its inverse class is the unordered pair {u,u⁻¹}. From any nonfixed orbit take four consecutive named positions. Their cross-ratio, in convention CR(a,b,c,d)=(a−c)(b−d)/((a−d)(b−c)), is
```
CR(x,gx,g²x,g³x) = (1+u)²/(1+u+u²) = (τ+2)/(τ+1),
τ=u+u⁻¹.
```
Here u has order 11, so all expressions are defined and the cross-ratio is not 1. Thus τ=(2−CR)/(CR−1), and the two roots of Z²−τZ+1 recover the inverse class. The formula transports through any projective chart. Three named orbit positions cannot distinguish classes without another mark: PGL₂ acts sharply transitively on ordered distinct triples. The sets of permitted orbit tuples for a class are the same PGL₂ orbit of the powers of u: conjugation by PGL₂ preserves the class here, because the split centralizer contains matrices of nonsquare determinant that can correct the determinant square class of the conjugator.

For a binary readout, the same three tests work in both fields: ask whether CR−a is a square for a=0,2,5, with the field known. None of those differences is zero. These are nonadaptive, exact, and optimal in number (five possible states).
```
p     representative u       CR values        three-bit codes
23    2,3,4,9,13             21,3,22,15,11    001,110,000,010,011
89    2,4,8,16,32            14,69,45,63,79   001,111,101,000,100
```

## One arbitrary bad reported point

The exact minimum prefix lengths are **seven reports at 23** and **six at 89**. These are for a fixed interval of consecutive orbit times and a single arbitrary replacement of one point, with unknown starting point and unknown chart, and no other side data.

Given two representatives u,v, any alignment of three indexed positions fixes the relative projective map. A fourth alignment holds iff its cross-ratio relative to that anchor triple agrees. So maximize the number of matches across all triple anchors, then across the ten pairs of distinct classes. This finite certificate gives the following maximum numbers of agreeing positions for prefix lengths n:
```
n       4  5  6  7  8  9  10 11
p=23    3  4  4  4  4  4   4  4
p=89    3  3  3  3  3  3   3  3
```
If the interclass Hamming distance is at least three, radius-one received words from the two classes are disjoint; if the distance is at most two, one report sequence within one error of each witnesses impossibility. For p=23 a length-six collision across classes 2 and 3 agrees at times 0,2,3,5; p=89 has every anchored triple available, giving distance two at length five.

### Exact replay
```js
for(const p of [23,89]){
 const m=x=>((x%p)+p)%p, pow=(x,e)=>{let r=1;
   for(;e;e>>=1,x=m(x*x))if(e&1)r=m(r*x);return r;};
 const inv=x=>pow(m(x),p-2);
 const cr=(a,b,c,d)=>m(m((a-c)*(b-d))*inv((a-d)*(b-c)));
 const u=Array.from({length:p-2},(_,i)=>i+2).filter(x=>pow(x,11)===1&&x<inv(x));
 const S=u.map(x=>Array.from({length:11},(_,t)=>pow(x,t)));
 const c=S.map(s=>cr(...s.slice(0,4)));
 console.log(p,u,c,c.map(x=>[0,2,5].map(a=>+ (pow(m(x-a),(p-1)/2)===1)).join("")));
 for(let n=4;n<=11;n++){
   let best=0;
   for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)
   for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)for(let c=b+1;c<n;c++){
     const x=S[i],y=S[j];let k=3;
     for(let d=0;d<n;d++)if(d!==a&&d!==b&&d!==c)
       k+=+(cr(x[a],x[b],x[c],x[d])===cr(y[a],y[b],y[c],y[d]));
     best=Math.max(best,k);
   }
   console.log(n,best);
 }
}
```

In the cyclic ledger, read the marked power with order eleven (the underlying Frobenius can have order 22 or 44 at p=89). This observes the missing projective relation, not an ordinary splitting type, not a new abelian input, and not a claim about elliptic torsion.
