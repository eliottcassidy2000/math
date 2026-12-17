# Exact span for depth-2/4 pairs with a shared middle zero

The [explicit depth-2/4 family](https://github.com/eliottcassidy2000/math/blob/2807fafc7dbce456516beadee54b64d67567c14f/research/gilbreath-admissible-depth-two-four-exact-transfer-family.md) can be optimized exactly within its marked type. Retain the five-gap controls, require exact transfer q=2^s, and require the middle entry in the second difference row to be zero on both sides. Allow any physical separation. For s>=14, the optimum **jointly admissible half-span** is

    9q/2 + C[s mod 12],
    C = (18,33,30,39,18,33,36,30,18,35,30,30).

Thus the 9/2 slope is forced by this zero flag, and the original +18 is optimal wherever it is admissible. Different endpoint marks extend the construction to *all* phases. No optimum shares a gap. A bridge strictly improves the common-site optimum in phases 1, 2, 3, 5, 6 and 9; phase 10 admits both kinds at the same cost. No assertion is made about pairs without the common zero, or actual consecutive prime occurrence.

### Two algebraic branches

Write the two ordered rows, not necessarily in chronological order, as A=(a,b,x+q,y,e) and B=(a,b,x,y+q,e), where a,b,x,y,e>0 and b>=2a. Put r=q/2. The common zero says

    (y=b or y=2(x+q)-b) and
    (y+q=b or y+q=2x-b).

Exactly two branches remain:

1. x=b+r, y=b, giving A=(a,b,b+3r,b,e), B=(a,b,b+r,b+2r,e).
2. x=b-3r, y=b-2r, giving b>3r.

In branch 2 each row sum is S=a+3b-3r+e. With no shared gap the span exceeds 6q; sharing one gap requires e=a and still exceeds 6q. Sharing two gaps requires e=b and the fourth gap of the first row to be a; B cannot be first since its fourth gap is b>a, while if A is first the span is 2S-a-b=a+7b-6r>6q. Starts at distances 1 or 2 are excluded by the [positive-drop overlap ceiling cited here](https://github.com/eliottcassidy2000/math/blob/3fc78eade57431864e843be125b9abfdfbd02fcd/research/gilbreath-first-drop-minimum-span-over-all-physical-shifts.md). So branch 2 cannot compete with any value in the table.

In branch 1, f=b-a is the first left difference in both rows. The next is |3r-f| versus |r-f|. A strictly dropping at depth 2 would force B to drop there too; the valid ordering therefore requires B at depth 2, and f>r/2. Write f=r/2+k, k>=1. A cannot share two gaps with B in either chronological order, since their fourth gaps are >=b>a. Sharing one gap requires e=a; then A has equal depth-three entries and a zero apex, contrary to the positive depth-four drop. A positive bridge may improve the cost of the *best admissible* pair by changing the sieve residues relative to a common-site join. It is therefore essential to include both forms.

### Finite optimization, including bridges

Without a bridge the cost is 9r+8a+6k+2e. For a bridge of length g>=1 the excess is 8a+6k+2e+g. Here e=a is impossible even with a bridge, by A's zero apex. The prefix sums with a bridge have twelve sites, so admissibility uses only odd primes through 11; deleting internal sites from a subdivided bridge preserves its length and admissibility. Full gaps are twice these half-gaps and hence all offsets share parity. Testing g up to the phase's upper bound certifies the exact minimum across both placements.

For the replay use cutoff 54 on the excess. All entries of every fold are integer-affine in q/4 on this finite parameter box for s>=14: the constants in the initial entries are bounded by 27, and each depth can at most double their absolute bound. A comparison of two cells has constant term of absolute value at most 864, below q/4. Zero flags and valuations therefore stabilize: any nonzero constant has valuation below s-2. The arithmetic filter has exponent period 60. (For conclusions about physical minimizer *counts*, bridge subdivision would need a separate check.)

```js
function test(s,C){const q=1n<<BigInt(s),r=q/2n,T=a=>{let z=[];while(a.length){z.push(a);a=a.slice(1).map((y,i)=>y>=a[i]?y-a[i]:a[i]-y)}return z;},v=x=>{if(!x)return -1;let n=0;while(!(x&1n)){x>>=1n;n++;}return n;};
let best=C+1, out=[];
for(let a=1;8*a+8<=best;a++)for(let k=1;8*a+6*k+2<=best;k++)for(let e=1;8*a+6*k+2*e<=best;e++){
if(a===e)continue;const score=8*a+6*k+2*e, aa=BigInt(a), b=aa+r/2n+BigInt(k),ee=BigInt(e), A=[aa,b,b+3n*r,b,ee],B=[aa,b,b+r,b+2n*r,ee], U=T(A),V=T(B),drop=X=>X.findIndex((row,i)=>i&&row[0]<X[i-1][0]);
let j=drop(U),l=drop(V);if(j!==4||l!==2||!U[j][0]||!V[l][0]||U.some((row,i)=>row.some((x,h)=>v(x)!==v(V[i][h]))))continue;
for(let order=0;order<2;order++)for(let g=0;score+g<=best;g++){let P=[0n]; const [X,Y]=order?[B,A]:[A,B]; for(let x of [...X,...(g?[BigInt(g)]:[]),...Y])P.push(P.at(-1)+x);
if([3n,5n,7n,11n].some(p=>BigInt(new Set(P.map(z=>z%p)).size)===p))continue;
if(score+g<best){best=score+g;out=[];}out.push([a,k,e,order,g]);}}
return [best,out];}
for(let s=14;s<74;s++){
 const [m,W]=test(s,54);
 if(m!==[18,33,30,39,18,33,36,30,18,35,30,30][s%12]) throw Error(s);
 console.log(s%60,m,W);
}
```
