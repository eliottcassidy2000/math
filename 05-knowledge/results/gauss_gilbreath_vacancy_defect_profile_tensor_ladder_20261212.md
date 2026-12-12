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
