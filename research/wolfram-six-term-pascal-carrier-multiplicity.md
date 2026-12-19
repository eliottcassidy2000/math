# How many shortest six-term Pascal carriers are there?

For binary polynomials of weight six with constant term one and divisible by (1+X)^d, the shortest degree has the [staircase from the six-run frozen carrier](https://github.com/eliottcassidy2000/math/blob/594886bbd7bc7d7a50ddd8fe5abca4c0d0825626/research/euler-rule210-six-run-frozen-carrier-width.md). The **number** of shortest normalized carriers has a separate exact staircase. Write T=2^floor(log₂d), and for d>T write U for the least power of two at least d−T.

| Condition | Shortest degree | Number of shortest carriers |
| --- | ---: | ---: |
| d=1 | 5 | 1 |
| d=2 | 6 | 3 |
| d=3 | 6 | 1 |
| T≥4, d=T | T+2 | 1 |
| T≥4, T<d≤3T/2 | 2T | (U−1)·binom(T/U,2)+binom(T/U−1,2) |
| T≥4, 3T/2<d<2T | 2T+2 | 1 |

For instance, at depths 9, 10, 11 and 12 the shortest degree stays 16, but the multiplicities are **21, 9, 3, 3**. In the frozen single-parity carrier the physical span is twice the degree plus one. This is only a statement about that polynomial family, not about arbitrary finite rows of a nonlinear rule.

## Proof

Divisibility by (1+X)^T=1+X^T says exponents pair by residue modulo T. At degree less than 3T, a class with an even nonzero count is a single pair, either short (spacing T) or long (spacing 2T). With six terms there are three pairs. After division by 1+X^T, long pairs vanish modulo 1+X^T; short pairs give one monomial in their respective residue classes. Since d>T, an even number of short pairs must occur, thus either zero or two. If there are two short residues r and s, the remaining valuation below T is exactly 2^v₂(|s−r|). Higher-layer terms do not change it: they are all multiples of 1+X^T. Therefore these short residues pay d−T exactly when r≡s mod U.

At d=T≥4, three short pairs with residues 0,1,2 give degree T+2. Any smaller degree allows fewer residues to pair, proving uniqueness. When d>T and U<T, degree below 2T permits only short pairs, which would leave an odd number. At degree 2T the only long pair is {0,2T}. The two short residues lie in 1,…,T−1 with no room for upper-shifted short pairs. Of the U residue classes there, U−1 contain T/U elements and one contains T/U−1. Taking two from one class gives the stated binomial count. When U=T, two distinct short residues cannot pay the required valuation. Three long pairs first fit at degree 2T+2, and their residues are uniquely 0,1,2 since 2T+2<3T. These are exactly the high-rung cases where the pair structure changes.

For d=1 the only minimal carrier is the six-term solid block. At d=2 or 3 the degree-five solid block fails. A weight-six degree-six carrier removes one interior exponent from the seven-term block. Modulo 2 the omitted exponent must be 1,3, or 5; divisibility by (1+X)^3 further requires its second binomial coefficient odd, leaving only 3.

The same pair argument also checks the [four-term boundary correction](https://github.com/eliottcassidy2000/math/blob/f6b37f0a015de8217291221fedb99e88656e1ff6/research/wolfram-rule210-complete-two-run-ancestry.md): when U=T the two short residues cannot pay, so two long pairs first fit at 2T+1, not 2T. In particular d=7 has degree 9.

```js
const z=(()=>{
let checks=0;
function multiple(a,d){
 for(let j=0;j<d;j++){let p=0;for(const i of a)if((i&j)===j)p^=1;if(p)return false;}
 return true;
}

let total=0;const out=[];
for(let d=1;d<=20;d++){
 const T=2**Math.floor(Math.log2(d)),u=d===T?0:2**Math.ceil(Math.log2(d-T));
 const n=d===1?5:d<=3?6:d===T?T+2:u<T?2*T:2*T+2;
 const q=u?T/u:0,choose=m=>m*(m-1)/2;
 const predicted=d===2?3:(T>=4&&u&&u<T?(u-1)*choose(q)+choose(q-1):1);
 let count=0;
 function go(a){if(a.length===5){total++;if(multiple([...a,n],d))count++;return;}
 for(let j=a.at(-1)+1;j<=n-(6-a.length-1);j++)go([...a,j]);}
 go([0]);if(count!==predicted)throw Error([d,n,count,predicted]);out.push([d,n,count]);
}
return {out,total};
})();
if(z.total!==141178)throw Error("multiplicity census");
console.log(z);
```
