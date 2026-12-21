# Seventh-moment complementary pin bound: 1754 depth-six ties

Conditional on a degree-57 Moore graph. Extend Hadamard's sixth-moment shore sampling and Gauss's joint Rado matching, rather than selecting a basis prematurely. The 16 untouched shores can be chosen with at most nine hidden -8 directions, giving 801 pins on the 41 other shores and 1754 depth-six ties. This is 24 above the unrestricted target, not a proof of existence.

## Heptagons of the full leaf graph

Let A be the 3192-leaf adjacency, with 57 shores each of size 56. Its spectrum is 56 (1), -1 (56), 7 (1672), -8 (1463). The shore-constant space has matrix J-I. On the complementary space A²=-A+56I, hence A³=57A-56I and A⁴=-113A+3192I there. Adding the shore-constant corrections gives:
- for distinct same-shore vertices x,y, (A³)xy=56 and (A⁴)xy=3024;
- for distinct-shore nonadjacent vertices, (A³)xy=54.

All of these walks are simple paths, since the girth is five and in the first case x,y have no common leaf neighbor, and in the second they are nonadjacent.

In a d-regular graph of girth at least five, a closed walk of length seven is a heptagon or a pentagon with one spur. Per pentagon, each orientation has 5(d-2) insertions away from its two cycle edges, and five zigzags along the edges (each zigzag has two equivalent insertion descriptions). Seven rotations yield 70(d-1) rooted walks. Thus, with C5=53,089,344,
C7=(tr A^7-70*55*C5)/14=108,643,550,400.

Only nonconsecutive, non-distance-two positions in a heptagon can repeat a shore. Write t for the number of repeated shores, t≤3. For a marked same-shore pair x,y, there are 56 choices of the short path x-u-v-y and 3024 choices of the length-four path. Exactly 54 of the latter meet u, necessarily as the first interior vertex; exactly 54 meet v, necessarily as the last. These sets are disjoint by triangle-freeness (u,v are adjacent). Hence

T1=sum t=57*1540*56*(3024-108)=14,334,122,880.

## Two marked repeats: exact census

Name the heptagon 0=x,1=u,2=v,3=y,4=c,5=w,6=z. The possible second same-shore pairs are precisely 1-4, 1-5, 2-5, 2-6. Each has exactly 54 completions for every fixed first short path.

For 1-4, c is the unique neighbor of y in u's shore; c differs from u. There are 54 length-three paths c to x (different shores, nonadjacent). These cannot meet u (same shore as c, no common leaf neighbor with c, and x adjacent u); they cannot meet v (not adjacent x or c); they cannot meet y (no two-edge x-y path). For 1-5, choose w in u's shore other than u and the unique neighbor of y in that shore: 54 choices. Each w has a unique common leaf neighbor with x and with y, giving z and c respectively, since w is nonadjacent to both and in distinct shores. These are different as x,y share no leaf neighbor. They cannot be u,v: w shares a shore with u, and the unique neighbor of v in u's shore is u. The other cases are obtained by reversing x-u-v-y. The two-mark count divides by two:

T2=sum binom(t,2)=57*1540*56*108=530,893,440.

Set p_j=(16)_j/(57)_j. Newton expansion in repeated-shore count gives the rigorous lower bound
E[C7(bank)] ≥ C7 p7 + T1(p6-p7)+T2(p5-2p6+p7).
The omitted third difference is nonnegative by inclusion-exclusion. This is a LOWER bound, needed because the next polynomial has negative leading coefficient.

## Positive seventh-degree spectral test

Take the 16-shore induced graph, d=15, n=896, subtract the constant-shore eigenvalues 15 and fifteen copies of -1. The remaining eigenvalues lie in [-8,7]. Write M for this contrast matrix. Use
q(x)=100x³-36x²-2199x+691,
f(x)=(7-x)q(x)².
This is nonnegative throughout the spectrum. Its coefficient of x^7 is negative, its coefficient of x^6 positive. Thus Hadamard's upper sixth-moment bound and the new lower seventh-moment bound give
E[tr f(M)]/f(-8) ≤ 236525677298765613158400 / 24794956180376127345600 < 10.

There is a bank with at most nine copies of -8. These are true supported ambient -8 modes by the minimum Rayleigh quotient. The complementary +7 pin dimension is 1672-55*16+9=801 or less. Apply Gauss's joint coordinate-basis/child matching proof [41-shore Rado bank](./gauss-moore-rado-41-shores-1759-ties.md), whose budget was 806, so all its Hall inequalities and reserved-shore cut checks hold at 801. The cost is 3249-41*56+801=1754.

## Exact arithmetic replay (JS)
```js
const b=16n,d=b-1n,n=56n*b;
const fall=(s,k)=>{let r=1n;for(let i=0n;i<k;i++)r*=s-i;return r};
const den=fall(57n,7n),P=k=>fall(b,BigInt(k))*(den/fall(57n,BigInt(k)));
const C6=2389839760n,T1=135181200n,T2=2457840n,C5=53089344n,C7=108643550400n,T7=57n*1540n*56n*2916n,TT7=57n*1540n*56n*108n;
let e6=C6*P(6)+T1*(P(5)-P(6))+T2*(P(4)-2n*P(5)+P(6))+T2/3n*(P(3)-3n*P(4)+3n*P(5)-P(6));
let e7=C7*P(7)+T7*(P(6)-P(7))+TT7*(P(5)-2n*P(6)+P(7));
let raw=[n*den,0n,n*d*den,0n,n*d*(2n*d-1n)*den,10n*C5*P(5),n*(5n*d**3n-6n*d*d+2n*d)*den+12n*e6,14n*e7+70n*(d-1n)*C5*P(5)];
let M=raw.map((x,i)=>x-(d**BigInt(i)+(b-1n)*(-1n)**BigInt(i))*den),q=[691n,-2199n,-36n,100n];
let num=0n;for(let i=0;i<4;i++)for(let j=0;j<4;j++)num+=q[i]*q[j]*(7n*M[i+j]-M[i+j+1]);
let v=q.reduce((a,x,i)=>a+x*(-8n)**BigInt(i),0n);
if(num/(15n*v*v*den)!==9n)throw Error("bound");
```
