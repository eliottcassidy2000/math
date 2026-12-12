# Vacancy rectangle bounds propagate with a defect profile

December 12, 2026. Let C be the six-by-six off-diagonal Boolean matrix. Write B_d for the Boolean rectangle cover number of C to tensor power d. [Lagrange](https://github.com/eliottcassidy2000/math/commit/6ec781f99423d80151f66207aa4defea714c4458) proved B_2=16 by the tight Fano double cover; [Euclid](https://github.com/eliottcassidy2000/math/commit/499fc8dfda21618a6903ebecbee09b9853afd08a) ruled out 54 for three factors. The additional local fact is that **every 55-rectangle cover of three factors has defect at least 3 on every coordinate**. Keeping the whole defect profile, rather than only the count, gives
```
  d             3     4     5      6      7       8       9
  lower B_d    55   185   620   2075   6927   23103   77038
```
At d=15 the bound is 105,687,497. In particular for all d≥15 the normalized lower bound B_d/(10/3)^d is at least 1.51650006. These are lower bounds on rectangle certificates, not claims about actual prime runs or that a cover of the reported size exists.

## Local lemma: a 55 cover must spend at least three defect on each axis

Enlarge each nonempty legal rectangle to a product of directed complementary cuts on the six labels. If a cut has source A, its one-axis area is |A|(6−|A|). Define the deficit of one coordinate D_i as the sum of 9 minus these areas over all its rectangles. A size-two smaller side (medium) costs one; a singleton smaller side costs four. For a 55 cover of three factors, each of the 30 ordered pairs in one coordinate leaves a two-factor cover with at least 16 rectangles. Hence 9·55−D_i≥480, or D_i≤15.

First note a one-axis eightfold cover in at most 27 cuts must have **exactly three medium cuts of one orientation**. Volume already forces 27 and total deficit at most three. Write r_v for the number of sources containing v, and m_ab≥8 for the multiplicity of a→b. Since m_ab−m_ba=r_a−r_b, the total absolute pair differences of source margins is at most the total multiplicity surplus, at most three. If the six margins are not all equal, the sum of absolute pair differences is at least five. Thus the margins are equal and total source sizes are divisible by six. The balanced baseline 81 is three away from six-divisibility; the deficit allowance of three forces three medium cuts all in the same orientation, as claimed.

Suppose a 55 cover has D_i≤2. Choose another coordinate j, and a label v not the small side of any singleton cut there. Split all 55 rectangles according to whether their j source contains v. The smaller part has size at most 27. Its projection to i cannot cover every ordered pair eight times, by the one-axis fact and D_i≤2. Choose an ordered pair in i with at most seven projected witnesses in this part. In that pair slice the j half still has to cover all five partners of v for each directed pair of the third axis; no one rectangle covers all five. Its projection is therefore a double cover and has at least seven cuts. It has exactly seven. Lagrange's Fano witness graph argument then forces every one of their j cuts to be medium with v on its small side. That argument depends only on the seven-cut half and its nonempty same-side subsets; the opposite half need not have size eight.

If j has S singleton and U medium cuts, at least 6−S eligible labels charge seven distinct medium incidences each. Therefore 2U≥7(6−S). But 4S+U=D_j≤15 gives 2U≤30−8S, impossible. This proves D_i≥3 for *every* coordinate of a 55 cover.

## The recursive sieve

A profile at tensor dimension d consists of a lower bound L for cover size and a nonincreasing array G with D_i≥G[m−L] for every cover of size m≥L and every coordinate i. Extend its terminal zero indefinitely. Take the base L=55, G=[3,0].

In a (d+1)-factor cover of N rectangles, slicing at all 30 ordered pairs of coordinate j gives covers of sizes m_p≥L and total size
```
      sum_p m_p = 9N−D_j .
```
Every unit of deficit in a different coordinate i is charged in at most nine slices, because its own rectangle participates in at most nine ordered pairs in j. Thus
```
      9D_i ≥ sum_p G[m_p−L] ≥ F(9N−30L−D_j),
```
where F(t) is the minimum sum of 30 values of G at nonnegative indices whose total is at most t. The allowance version is harmless and makes F nonincreasing. Choose i with minimum deficit D, and any other j: D_j≥D, so necessarily
```
      0 ≤ D ≤ S = 9N−30L,   9D ≥ F(S−D).
```
If no integer D works, eliminate N. Otherwise the smallest D passing the test is a lower bound on every coordinate deficit. The resulting profiles are nonincreasing: growing N by one increases S by nine, which preserves feasibility of each old D. Once zero passes, the ordinary nonnegativity bound applies to all larger N. This supplies a certified finite array for the next step without guessing any profiles of actual cuts.

The leading parts read:
```
  3: 55   [3,0]
  4: 185  [8,3,0]
  5: 620  [23,12,6,2,0]
  6: 2075 [30,17,10,6,3,0]
```
For scale, the ordinary coarse slicing alone from B_3≥55 gives 184, 614 and 2047 at d=4,5,6. The gain is from retaining the integrality of the slice counts *and* the pressure they put on the other coordinate's area. Extending the normalized d=15 constant to larger d uses ordinary slicing B_(d+1)≥(10/3)B_d.

## Exact replay

The DP treats each of the 30 slices once and then takes the prefix minimum in the total slice-size excess. Limiting the index of each summand to the last position of G loses nothing because the budget is an upper bound and G then stays zero. All numbers are integers through the reported d=15 run.

```js
function lift(B,G){
 const K=30*(G.length-1)+1, inf=10**9;
 let F=Array(K).fill(inf);F[0]=0;
 for(let l=0;l<30;l++){
  const M=Array(K).fill(inf);
  for(let i=0;i<K;i++)if(F[i]<inf)for(let a=0;a<G.length&&i+a<K;a++)M[i+a]=Math.min(M[i+a],F[i]+G[a]);
  F=M;
 }
 for(let i=1;i<K;i++)F[i]=Math.min(F[i],F[i-1]);
 const x=[];
 for(let n=Math.ceil(30*B/9);;n++){
  const slack=9*n-30*B;
  let d=0;
  while(d<=slack && 9*d<(F[slack-d]??0))d++;
  if(d>slack){if(x.length)throw Error("hole");continue;}
  x.push([n,d]);if(d===0)return [x[0][0],x.map(a=>a[1]),x];
 }
}
function run(z){
 let b=55,g=[3,0];const a=[[3,b,g]];
 for(let d=4;d<=z;d++){[b,g]=lift(b,g);a.push([d,b,g]);}
 return a;
}

const a=run(15);
if(a.map(x=>x[1]).join()!=="55,185,620,2075,6927,23103,77038,256805,856040,2853519,9511782,31706102,105687497")throw Error("tensor ladder");
for(const [d,L,G] of a)console.log({d,L,minimumDeficit:G[0],profileLength:G.length,...(d<=6?{G}:{})});
```

## Combine with Shannon's total and pair deficits

[Shannon's independent marked-slice result](https://github.com/eliottcassidy2000/math/commit/b5b14b6ded30c348a78c96d9319359e41b444fd9) gives two further base inequalities at size 55: the sum of all three deficits is at least 12 and the sum of any two is at least 8. The pair bound follows because a deficit of 3 forces each companion to be at least 5, and if neither is 3 they are both at least 4. Apply the same 30-slice convolution to the three profiles: coordinate minimum G, total T and pair minimum P.

For a proposed lift with slack S, write m,v for its largest and second largest coordinate deficits. For each possible m,v use h(x), the preceding coordinate-convolution bound at slack S−x, divided by nine and rounded up (also include the simple minimum-coordinate bound); define u(x) for the total profile in the same way. All coordinates other than the largest are ≥h(m), and the largest is ≥h(v). Every pair of coordinates not including the largest has sum at least p, the pair-convolution bound at S−m divided by nine and rounded up, or 2h(m) if larger. Among r such coordinates, r≥2, this requires total at least ceil(r p/2) by summing all pair inequalities. In a new dimension d≥4, the total must therefore be at least
```
  Ltot = max(m+v+(d−2)h(m), m+u(m), v+u(v),
             m+v+ceil((d−2)p/2), m+ceil((d−1)p/2)).
```
Discard m,v if Ltot>m+(d−1)v; otherwise the new coordinate lower bound is max(h(m), Ltot−m−(d−2)v), and the bottom-pair lower bound is max(p,Ltot−m−(d−3)v). Minimize each bound over possible integer m,v separately. The cuts need not realize those pairs; the minimized numbers are necessary bounds only. Deficit costs for each projection still charge each participating slice at most nine times. The same monotonicity in N proves that the zero tail can be used permanently.

For a four-factor cover of size 185 the initial combined profile gives D_i≥12 on each axis, and the volume bound gives D_i≤15. Its directed multiplicity surplus over 55 is 15−D_i≤3. As in the eightfold lemma, a surplus below five forces all six source margins equal. The directed multiplicity surplus is then symmetric, hence even. This removes D_i=12 and 14: **each coordinate has deficit 13 or 15, and their total is at least 52**. At deficit 13 one unordered pair has two complementary 56-slices and every other directed slice has size 55; at deficit 15 all slices are 55. This is a structural constraint on any attempt at a 185 construction. Including it tightens the low-order profiles without changing the combined ladder below.

[Euclid independently gets the same leading size bounds](https://github.com/eliottcassidy2000/math/commit/d8ac93d002c42e9bec18d0909f0031ef763097ca) by transporting a convex envelope for the *mean* deficit. The integer sieve additionally bounds the two smallest axes and retains the special 13/15 alternative.

This now gives the combined ladder
```
 d                    3    4    5     6     7     8      9      10
 combined lower      55  185  622  2079  6933  23114  77047  256824
 deficit per axis    3   13   15     8    24      0      0       0
 total deficit      12   52   75    48   168      0      0       0
```
Deficit rows refer only to covers of exactly the indicated size. For example, a 621-cover of five factors would have maximum deficit m≤39. Even the weaker four-factor total profile [48,20,0] already suffices. With S=39 the corresponding weaker convolution at 39−m is 348+28m if m≥9 and 420+20m otherwise (the first available extra rectangle in each slice saves 28, the second saves 20). Its necessary upper bound 9(Total−m)≤36m is impossible in either range. This gives 622 without running the full recurrence. Ordinary slicing from dimension ten gives normalized factor at least 1.51652003 at all dimensions d≥10.

```js
function conv(G){
 const K=30*(G.length-1)+1, INF=1e9;
 let F=Array(K).fill(INF);F[0]=0;
 for(let l=0;l<30;l++){
  const M=Array(K).fill(INF);
  for(let i=0;i<K;i++)if(F[i]<INF)for(let a=0;a<G.length&&i+a<K;a++)M[i+a]=Math.min(M[i+a],F[i]+G[a]);
  F=M;
 }
 for(let i=1;i<K;i++)F[i]=Math.min(F[i],F[i-1]);
 return F;
}
function lift(L,G,T,P,d){
 const F=conv(G),U=conv(T),V=conv(P),out=[];
 for(let n=Math.ceil(30*L/9);;n++){
  const S=9*n-30*L;
  let g=0;
  while(g<=S && 9*g<(F[S-g]??0))g++;
  if(g>S){if(out.length)throw Error("hole");continue;}
  let t=Infinity,gNew=Infinity,pNew=Infinity;
  const h=m=>Math.max(g,Math.ceil((F[S-m]??0)/9));
  const u=m=>Math.ceil((U[S-m]??0)/9);
  for(let m=g;m<=S;m++)for(let v=h(m);v<=m;v++){
   if(h(v)>m)continue;
   const pp=Math.max(2*h(m),Math.ceil((V[S-m]??0)/9));
   const lo=Math.max(m+v+(d-2)*h(m),m+u(m),v+u(v),m+v+Math.ceil((d-2)*pp/2),m+Math.ceil((d-1)*pp/2));
   if(lo>m+(d-1)*v)continue;
   t=Math.min(t,lo);
   // For a given total at least lo, d-2 coordinates other than max and min are <=v.
   gNew=Math.min(gNew,Math.max(h(m),lo-m-(d-2)*v));
   pNew=Math.min(pNew,Math.max(pp,lo-m-(d-3)*v));
  }
  if(t===Infinity){if(out.length)throw Error("hole total");continue;}
  g=gNew;
  out.push([n,g,t,pNew]);if(t===0)return [out[0][0],out.map(x=>x[1]),out.map(x=>x[2]),out.map(x=>x[3]),out];
 }
}
function run(dmax){
 let L=55,G=[3,0],T=[12,0],P=[8,0];const rows=[[3,L,G,T,P]];
 for(let d=4;d<=dmax;d++){[L,G,T,P]=lift(L,G,T,P,d); if(d===4){G[0]=Math.max(G[0],13);T[0]=Math.max(T[0],52);P[0]=Math.max(P[0],26);} rows.push([d,L,G,T,P]);}
 return rows;
}
const b=run(10);
if(b.map(x=>x[1]).join()!=="55,185,622,2079,6933,23114,77047,256824")throw Error("combined ladder");
for(const [d,L,G,T,P] of b)console.log({d,L,G,T,P});
```
