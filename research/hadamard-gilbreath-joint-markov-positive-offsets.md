# Exact positive dyadic offsets for joint Markov cooling

The nonmonotone ordering already occurs at three consecutive offsets: for one positive three-state generator, the limiting probability of no ceiling at matched rare-event scale is higher at depth 2^k+1 than at 2^k, but lower at 2^k+2 than at either. This is a correlated tape control, not a statement about actual prime half-gaps.

Use the notation of the [joint Markov cooling model](./hadamard-gilbreath-joint-markov-cooling-order-reversal.md): endpoint block T, entrance u, exit v, Perron root rho and eigenvectors r,l with lr=1, separator stationary mass pi_*, C=(ur)(lv). Fix c>=0. For d=2^k+c and n rho^d -> s the probability of no ceiling tends to

    exp(-pi_* s [ C/(1-rho) - R_c ]).

Here is a finite transfer-matrix formula for R_c. For a run with j available windows put L=j+c. Use the 2^c binary sequences z annihilated by the c-th forward XOR difference; their first c bits are free. For c=0 use just the zero sequence. Set

    A_a(x)=u_x l_(x xor a),    B_a(x)=r_x v_(x xor a),
    M_ab(x,y)=T_xy T_(x xor a,y xor b) / rho.
    R_c = rho^(-c) sum_{j>=1} sum_z
          A_(z_0) M_(z_0,z_1) ... M_(z_(L-2),z_(L-1)) B_(z_(L-1)).

The transfer sum is genuinely finite after geometric resummation. Take P any power of two with P>=max(c,1). All the z are P-periodic, since (1+X)^c divides 1+X^P over F_2. For j=1,...,P write the corresponding product as W, and let K be the product of the next P transition matrices starting at z_(L-1). Replace W B by W(I-K)^(-1) B. Each M_ab is bounded entrywise by (max T)T/rho, so every such K has spectral radius at most (max T)^P<1. For c=1 the only sectors are z=0 and z=1. For c=2 they are the four possible period-two words, so alternating mismatch has its own channel.

Proof: a ceiling at depth d requires every source in its window to be an endpoint, where absolute difference reduces to XOR. Since (1+X)^d=(1+X^(2^k))(1+X)^c, the j output bits are the c-th XOR differences of the aligned mismatch between the first and last length-L words. No ceiling is exactly that the mismatch belongs to the kernel above. For fixed j and large k, the words are disjoint, with bridge T^(2^k-L+1). Divide the safe weight by rho^d and take its Perron limit: the bridge contributes rho^(1-L-c), and the remaining entrance, paired transitions and exit give the stated term. Before or after the limit, the scaled probability of a run of length d+j is bounded by a constant times rho^(j-1). The sum therefore commutes with the limit. Excursions from the separator regenerate independently and their number divided by n tends to pi_*; sandwich by deterministic excursion counts, as in the original two-offset formula. End fragments contribute probability O(rho^d) by stationarity and the same geometric tail.

## Strict nonmonotonicity

Use the transition rows (0.2,0.4,0.4), (0.1,0.5,0.4), (0.41,0.27,0.32). Then rho=3/5, r=(1,1), l=(1,4)/5 and C=34/125. The intervals below are rational bounds, not numerical fits. The tail after 40 summands is at most (17/25)(3/5)^40; each summand was compared in exact integer arithmetic.

| Offset | Bound on scaled safe weight |
|---:|:---|
| -1, from the first two-offset calculation | (0.197088, 0.197090) |
| 0 | (0.203629, 0.203630) |
| 1 | (0.218223, 0.218224) |
| 2 | (0.199883, 0.199884) |
| 3 | (0.199979, 0.199980) |

At matched s, larger R means a higher probability of no ceiling. Neither distance from the dyadic rung nor the number of low one-bits orders the offsets: 3 has two low one-bits but is safer than 2. For a separate rank-one check, when the interior labels are independent fair bits, every c>=1 gives R_c=C/(2-rho): each aligned pair includes at least one independent fair bit, since L>=2, and the c-th difference map has rank j. In this special class the entrance/exit bias affects c=0 but every positive offset erases it.

## Exact replay (JavaScript)

```js
const Q=[[2n,4n],[1n,5n]],u=[41n,27n],l=[1n,4n];
const J=40, bands=[[203629n,203630n],[218223n,218224n],[199883n,199884n],[199979n,199980n]];
function safeNum(c,j){
 const L=c+j;let sum=0n;
 for(let m=0;m<2**c;m++){
   const z=Array.from({length:c},(_,i)=>m>>i&1);
   while(z.length<L){
     let s=0; for(let i=0;i<c;i++) if((i&c)===i)s^=z[z.length-c+i];
     z.push(s);
   }
   let a=[0,1].map(x=>u[x]*l[x^z[0]]);
   for(let i=1;i<L;i++)a=[0,1].map(y=>a.reduce((s,b,x)=>s+b*Q[x][y]*Q[x^z[i-1]][y^z[i]],0n));
   sum+=a[0]+a[1];
 }
 return sum;
}
for(let c=0;c<bands.length;c++){
 let num=0n;
 for(let j=1;j<=J;j++)num+=safeNum(c,j)*60n**BigInt(J-j);
 num*=2n*5n**BigInt(c);
 const den=2500n*3n**BigInt(c)*60n**BigInt(c+J-1);
 // Tail <= C rho^J/(1-rho) = (17/25)(3/5)^J.
 const tailN=17n*3n**BigInt(J),tailD=25n*5n**BigInt(J);
 const [lo,hi]=bands[c];
 if(!(lo*den < num*1000000n && (num*tailD+tailN*den)*1000000n < hi*den*tailD))throw Error(c);
 console.log([c,Number(lo)/1e6,Number(hi)/1e6]);
}
```
