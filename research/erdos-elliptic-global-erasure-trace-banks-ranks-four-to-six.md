# Global single-erasure trace banks in binary ranks four, five and six

Suppose a multiquadratic trace wheel has rank r and all r dual coordinates are the independent rational-CM characters. In [Shannon's erasure problem](https://github.com/eliottcassidy2000/math/blob/e4d636f169a7a5fe4aaff835e5c15c129b19931a/research/shannon-elliptic-sparse-multiquadratic-lanes-and-sperner-erasure.md), drop the requirement that the original r-lane basis remain in the bank. The global minima for r=4,5,6 are **7, 9, 10** respectively. Rank four beats the basis-retaining construction by one lane. Ranks five and six do not.

We use the [trace-bank span criterion](https://github.com/eliottcassidy2000/math/blob/38b0e6fb901e812284cfa5e653cffbfa32451989/research/riemann-elliptic-multiquadratic-lanes-and-unique-mod24-triple.md): the lanes must span the whole quotient, and the zero-coordinate lanes must span each named CM hyperplane. Apply the criterion after deleting any one lane. Everything below is exact binary linear algebra. The output identifies isogeny classes from infinite exact trace streams; it neither estimates a rank nor proves BSD.

## A symmetric Gram obstruction

Write the r named coordinate rows of the lane bank as independent vectors v_i of length n. Each row has weight at least two by global robustness. It has weight at most n-r: to span an (r-1)-dimensional hyperplane after erasure, at least r zero-coordinate columns must be available. Moreover, the support of every v_j, for j other than i, has at least two sites outside the support of v_i, again by erasure robustness of the hyperplane. If n<=r+2, all rows are pairs and any two are disjoint, impossible for r>=3 because 2r>r+2.

Suppose now n=r+3. Each row has weight two or three, any pair row is disjoint from every other row, and any two triples meet in at most one site. Fix any triple row i. Its zero-coordinate columns are exactly r in number. The other r-1 rows restricted to them form a binary [r,r-1] code with no word of weight one: such a word would vanish after one erasure, violating rank. The only such hyperplane is the even-weight code, because a defining parity check must have a 1 in every slot. Hence any other triple meets i in exactly one site. In the standard dot product over F2 the row Gram matrix is consequently zero on the pair rows and all ones on the triple rows. Its rank is at most one.

The radical of the row space therefore has dimension at least r-1. It lies inside the orthogonal complement in F2^n, whose dimension is n-r=3. Thus r<=4. This proves the lower bound n>=r+4 for every r>=5 when all coordinates are marked CM characters, with no backbone requirement.

Rank-four attainment: number the rows by bits 1,2,4,8. The lane columns 1,2,4,7,9,10,12 work (the integer denotes the binary column). The four minimum banks are precisely its coordinate permutations, as the exact census below checks. Ranks five and six attain n=r+4 using the original coordinate basis plus four extra lanes: choose five or six distinct two-element supports on the four extras as the named row patterns. Every row has an extra 1 outside each other row, so Shannon's erasure construction applies. In rank five the unrestricted census has 1,065 optimal labeled banks. Labeling here refers to fixed named coordinate bits, not to an ordering of the lanes.

## Exact finite replay

A set spans after any one erased lane iff every nonzero functional sees at least two lanes on which it is 1. For a CM hyperplane, the test is the same with columns restricted to that hyperplane and functionals taken modulo its defining coordinate. The zero lane can always be dropped. These masks test the exact property directly; the mathematical lower bound above does not depend on the enumeration.

~~~js
function scan(r,max) {
 const N=1<<r,L=N-1,pc=new Uint8Array(N);for(let i=1;i<N;i++)pc[i]=pc[i>>1]+(i&1);
 const conditions=new Set();
 for(let i=-1;i<r;i++)for(let a=1;a<N;a++){
 if(i>=0&&(a>>i&1))continue;
 let m=0;for(let x=1;x<N;x++)if((i<0||!(x>>i&1))&&(pc[a&x]&1))m|=1<<(x-1);
 conditions.add(m);
 }
 const C=Uint32Array.from(conditions), all=[];
 for(let k=r+1;k<=max;k++) {
   const sol=[];let tested=0;
   function rec(pos,left,B) {
     if(left===0){tested++;for(let i=0;i<C.length;i++){const v=B&C[i];if(!v||!(v&(v-1)))return;}sol.push(B);return;}
     for(let i=pos;i<=L-left;i++)rec(i+1,left-1,B|(1<<i));
   }
   rec(0,k,0);all.push([k,tested,sol.length]);
   if(sol.length)return {r,count:sol.length,min:k,sol,all,conds:C.length};
 }
 return {r,all,conds:C.length};
}
const four=scan(4,7), five=scan(5,9);
if(four.min!==7||four.count!==4||five.min!==9||five.count!==1065)throw Error("census");
console.log(four,five.all);
~~~

## Unified construction through all nine rational CM fields

[Kaczynski independently obtained the global nine-field minimum 13](https://github.com/eliottcassidy2000/math/blob/bec2fa277ec638d6771fa8de3322e9f9ef90569c/research/elliptic-nine-cm-thirteen-erasure-lanes.md). His check-column construction fills the two intervening ranks as well. The global minima for r=3 through 9 are therefore **6, 7, 9, 10, 11, 12, 13**, in order. The Gram argument above supplies one common lower bound for r=5 through 9, and the following table gives attainment.

Take the parity-check columns to be the binary names 1 through n in redundancy space F2^(n-r). Each row support is a displayed triple of names with XOR zero. In each support, no proper nonempty subset sums to zero and no column outside the support belongs to its span, which consists of 0 and the three names themselves. The displayed rows are independent by binary elimination and thus span the full kernel of the check matrix. That kernel contains no word of weight one. For a named row with support T, restriction to columns outside T kills exactly its one-dimensional span. A restricted codeword of weight one would express an outside check column as a sum of check columns from T, impossible. Thus every named hyperplane read keeps full rank after one erasure, as does the full read.

~~~text
4 7: 1,2,3  1,4,5  1,6,7  2,4,6
5 9: 1,2,3  1,4,5  1,6,7  1,8,9  2,4,6
6 10: 1,2,3  1,4,5  1,6,7  1,8,9  2,4,6  2,8,10
7 11: 1,2,3  1,4,5  1,6,7  1,8,9  1,10,11  2,4,6  2,8,10
8 12: 1,2,3  1,4,5  1,6,7  1,8,9  1,10,11  2,4,6  2,8,10  4,8,12
9 13: 1,2,3  1,4,5  1,6,7  1,8,9  1,10,11  1,12,13  2,4,6  2,8,10  4,8,12
~~~

The column names in this table are for the parity-check space, not the trace lane integers from the rank-four example above.
