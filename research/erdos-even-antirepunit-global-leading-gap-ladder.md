# Even-width first-excess full top gap ladder (all radices)

2026-12-23. Extend [three-gap local exchange](https://github.com/eliottcassidy2000/math/commit/a309d45ea42da17e03e38ac875e8dad32475fc03), [Hadamard's all-odd lexicographic sector](https://github.com/eliottcassidy2000/math/commit/8977d0357ddd736388fb4d7b8859784074582b40), [the central three-defect runner-up](https://github.com/eliottcassidy2000/math/commit/232dd99bef09b41abe31e878a82137160e54a9fb), and the recent independent third-fiber/deletion arguments. The new conclusion is a global ordered ladder of size growing with width, not merely the all-odd sector, and covers b=3,4 as well as large radices.

**Theorem.** For every radix b>=3 and even width r>=12, at the first-excess fold m=2b-1 the largest distinct fiber is the established one-defect maximum. The NEXT floor((r-2)/4) distinct fiber values are exactly the three-defect triples
    {1,j,r-4-j}, j=1,3,5,... <= (r-4)/2,
in that strictly decreasing order. No mixed-parity triple, three-defect triple without a 1, higher-defect central word, or noncentral word intervenes among these values. The runner-up j=1 has 2r named residues; j=(r-4)/2 (when odd) also has 2r; interior j>=3 with unequal other gaps has 4r. The leading one-defect maximum has 2r named residues. At r=14 this yields the fourth distinct level, at r=22 the sixth, and at r=120 the first 30 levels inclusive of the maximum.

## Notation and prior inequalities

Write N=r-3, M=r-2, Q=r-4. Use g_n, C,K,L,rho as in the cited cubic recurrence. Normalize f_n=g_n/rho^n, a=lim f_n, h=f_1, u=f_3. Odd f decrease strictly to a from above; even increase strictly to a from below. The negative even indices are 0, and 2 in radix 3. The variable normalized score is
    J(i,j,k)=rho sum f_i f_(M-i) - f_i f_j f_k
with the sum over the three gaps and total i+j+k=N. Denote phi(i)=f_i f_(M-i).
From the previous paper, rho a>h u; phi(1) is the largest odd pair score; and rho eta>a h with eta=f_2 for b>=4, f_4 for b=3. We also use the proved contraction of odd differences: alpha=(f_3-f_5)/(f_1-f_3), and d(n+2)<=alpha d(n). Transferring two units from a smaller positive odd gap >=3 to a larger odd gap strictly improves the score.

## 1. Shared gap 1: place the entire odd row above the mixed row

For triples (1,j,k), j+k=Q is even. Subtract the same exact term rho phi(1) in every comparison. The residual is
    F(j,k)=rho(f_j f_(k+2)+f_k f_(j+2))-h f_j f_k.

For odd j,k>=3, all four variables are >a and f_j,f_k<=u. Therefore, with x=f_j,y=f_k,
    F(j,k) >= rho a(x+y)-h xy > (2rho-h)a².
The strict inequality follows because the displayed bilinear form is increasing on [a,u]^2 (rho a>h u), and x,y>a.

For even j,k with nonnegative f values, x,y<=a and both complementary factors <=a. Thus
    F(j,k) <=rho a(x+y)-h xy <=(2rho-h)a²,
using monotonicity on [0,a]^2. If one gap has negative f, its own pair absorbs the cubic bonus since rho eta>a h. The remaining pair is at most rho a²<(2rho-h)a². Two negative even gaps are impossible for this fixed-gap comparison at r>=12 (Q>=8). This proves strict separation of the entire all-odd row (except its already-known maximal j=1) from the entire mixed row sharing gap1.

At fixed first gap1, successive transfers from the smaller positive odd gap to the larger strictly improve J until the smaller hits1. Thus the odd row is ordered, with no ties between its distinct unordered triples.

## 2. Every triple without a gap1 is below that whole row

If all three gaps are odd and none is 1, each normalized factor is <=u, hence J<=3rho u². If the triple has two even gaps and no1, its odd pair is <=u² and both even pair terms are <=a². If a single even gap is negative, the negative pair absorbs the possible positive triple term by rho eta>a h. If both even gaps are negative the cubic term is nonpositive. Thus the same upper bound 3rho u² holds.

Every all-odd row member with j,k>=3 has J>=rho[a h+2a²]-h u². Therefore strict separation follows from
    rho [ a(h-a) - 3(u²-a²) ] > h u².                 (1)

For b>=6, use the preceding paper's uniform inequalities C>=8b², a>=1/(b+1), h<=3/(b+1)<=3a, rho>C, d(1)>2b/C, alpha<.01. Since u-a<=alpha d(1)/(1-alpha) and h-a>=d(1),
    a(h-a)-3(u²-a²)
      >= a d(1)-6h alpha d(1)/(1-alpha)
      >= (1-18/99) a d(1).
Multiplying by rho gives > (81/99)2b/(b+1)>h³>=h u². This proves (1) for all large radices without estimating their roots. For b=3,4,5 insert the rational interval bounds in the preceding paper: (a lower, a upper, h lower, h upper, u upper) are respectively
    (.073,.075,1.364,1.365,.147),
    (.205,.208,.777,.779,.212),
    (.261,.263,.472,.473,.263).
In each case rho_lower*[a_lower(h_lower-a_upper)-3(u_upper²-a_lower²)]>h_upper*u_upper² directly. Hence (1) holds in the remaining bases as well.

## 3. Delete into a triple OUTSIDE the entire ladder

The step-two graph on the r marked positions is the disjoint union of two cycles of length r/2>=6. Take any five selected defects. Their induced subgraph in this graph is a disjoint union of paths, because no full cycle fits in five vertices. A bipartite graph on five vertices has an independent three-set. Keep that three-set and delete all the other defects in pairs, using the previously proved strict removal theorem (including the ternary central monotonicity established in the cited runner-up proof).
The surviving three marks have no cyclic distance-two pair, hence their gap triple contains no 1. The original five-or-more-defect word is strictly BELOW that surviving off-ladder three-defect word, which by (1) is below even the last ladder member. This is the stronger deletion argument needed for the ENTIRE ladder, not just the first or second triple.

## 4. Excluding noncentral words

For b>=4 the cited runner-up proof's quantitative noncentral separation compares ALL three-defect words against noncentral words; this covers the whole ladder. For b=3 use its W=48 comparison F_noncentral<=48 Fmax/49. The central maximum at even width is Fmax=tr(A^r)-g_(r-1). Since r is even, Fmax/rho^r>=1-f_(r-1)/rho. For a ladder triple with j,k>=3, its positive pair contribution beats its whole cubic correction (rho a>h u). Hence
    F_ladder >= Fmax-2g_(r-1),
    (Fmax-F_ladder)/Fmax <= 2 f_(r-1)/(rho-f_(r-1))
      < 2*.079/(10.992-.079) < 1/49.
Here r>=12 implies f_(r-1)<=f_5<.079 from the certified ternary bracket. The already-proved ternary runner-up (j=1) is still larger. Thus every ladder member is above every noncentral word, even in radix3.

There are floor((r-2)/4) odd j in the specified range. A triple with one repeated gap has one cyclic order and r marked rotations (2r after the sign choice); a triple with all distinct gaps has two cyclic orders and r rotations each (4r after sign). For r>=12 no triple on this row has all three gaps equal. This gives the stated counts.

## Exact verification

Replayed every competing unordered gap triple at b=3..30 and r=12,14,..120: 1,540 radix-width cases, 688,044 triple comparisons. For each, checked strict ladder order and that every off-ladder triple is below the smallest ladder member.

```js
let count=0,triples=0;
for(let b=3;b<=30;b++){
 let C=1n;for(let j=1;j<=b;j++)C=C*BigInt(2*b-j)/BigInt(j);
 let K=C*BigInt(b-1)/BigInt(b+1),L=BigInt(2*b-1);
 let g=[-L-1n,C-K+2n*L,C*(C-K-L-1n)+2n*K-L*(L+1n)];
 for(let n=3;n<=120;n++)g.push(C*g[n-1]+(C+L)*g[n-2]-(C*L-K)*g[n-3]);
 for(let r=12;r<=120;r+=2){
   let N=r-3,sc=a=>a.reduce((v,i)=>v+g[i]*g[r-2-i],0n)-a.reduce((v,i)=>v*g[i],1n);
   let values=[];for(let j=1;j<=(r-4)/2;j+=2)values.push(sc([1,j,r-4-j]));
   for(let i=1;i<values.length;i++)if(values[i]>=values[i-1])throw Error("order");
   for(let i=0;i<=N;i++)for(let j=i;j<=N-i-j;j++){
     let k=N-i-j;triples++;
     if(i===1&&j%2===1&&k%2===1)continue;
     if(sc([i,j,k])>=values.at(-1))throw Error("off-ladder");
   }
   count++;
 }
}
console.log({count,triples}); // 1540,688044
```

Archive joins: [March depth-width-carry obstruction](https://github.com/eliottcassidy2000/math/commit/e11da966cd2538635e38482ea1370cfc5109e58a) motivates the named independent-three extraction rather than relying on defect count alone; [March cycle reversal/path register](https://github.com/eliottcassidy2000/math/commit/36b65ead5a850b0b029869b411bddb7caa78a810) records why a local reversal must account for all interactions, here supplied exactly by the polymer removal inequality; [July relation-lattice exact main term/collision residual](https://github.com/eliottcassidy2000/math/commit/f2f287073bf7833f1c3f3302146f96c8696e9608) motivates subtracting the shared exact phi(1) rather than approximating it by independent marginals. The first-excess convolution ladder is not a digit proof for pi. Beyond the gap1 row, full mixed-parity insertion remains open here.
