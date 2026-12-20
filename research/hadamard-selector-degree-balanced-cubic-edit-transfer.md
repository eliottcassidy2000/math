# Degree-balanced edits pay only when a third read is omitted

[Euler's finite edit transfer](https://github.com/eliottcassidy2000/math/blob/f0c0ccfa9e881e715e8fdede4320e778e763da9d/research/euler-selector-finite-poisson-and-edit-transfer.md) and [Heraclitus's exact matching-defect repair](https://github.com/eliottcassidy2000/math/blob/2d0df09f591ff3c3c5af23d2920ebb05c379a72a/research/heraclitus-selector-upper-stability-with-matching-defect.md) combine more tightly than an unsigned pair union bound.

Let G,H be k-regular compatibility graphs on the same 2k physical vertices, with all omissions outside the core unrestricted. Omit a uniform r-subset of N physical reads. Let S(G) be the chance the omitted core sites form a clique in G, and let e=|E(G) symmetric-difference E(H)|. Then

    |S(G)-S(H)| <= (e/2) *
      [C(N-k-1,r-2)-C(N-2k,r-2)] / C(N,r).

Here a binomial coefficient outside its range is zero. The formula is zero for r<3. For a balanced repair with d missing internal edges per shore and matching deficiency h, its prefactor e/2 is exactly 2d+h.

## Proof

Write c_j(G) for the number of j-cliques. At j=0,1,2 the counts agree. For j>=3, every clique lost from G contains an edge in G minus H, and its other j-2 vertices lie among at most k-1 common neighbors of that edge in G. Analogously for gains in H. There are e/2 lost edges and e/2 gained edges, so the unsigned difference of clique counts is bounded by the larger count, not the sum:

    |c_j(G)-c_j(H)| <= (e/2) C(k-1,j-2).

Weight each core clique by C(N-2k,r-j)/C(N,r), then use Vandermonde and subtract j=2. No independence or limit is used. If named edges and exact common-neighbor sizes are available, replace the uniform bound at each j with the maximum of the two sums of C(common-neighbors,j-2) over their respective edges.

In the critical window k,r of order sqrt(N), let mu=2kr/N approach a fixed positive number. Dividing by the older e*r(r-1)/(N(N-1)) bound gives the limiting factor (exp(-mu/2)-exp(-mu))/2, at most 1/8 at mu=2 log 2. The binomial ratio is just the probability to avoid a prescribed set in a sample of r-2 from N-2, so each exponential follows directly from the product formula. As mu tends to zero the improvement factor is asymptotic to mu/4: the change in odds starts at three core omissions, not two.

## Sharpness with a four-edge switch

Start G from two k-cliques with a perfect matching across the shores, for k>=4. Label the shores a_i,b_i with a_i matched to b_i. To get H delete a_1 a_2 and b_3 b_4, and add a_1 b_3 and a_2 b_4. The graphs remain k-regular. At j=3 the two deleted internal edges destroy 2(k-2) triangles, the two new cross edges add exactly four. At j>=4 no mixed clique can be created: cross degrees are at most two and the new cross graph has no 4-cycle. Thus

    c_j(G)-c_j(H) = 2 C(k-2,j-2) - 4 [j=3]   (j>=3).

The finite odds difference consequently equals

    [2(C(N-k-2,r-2)-C(N-2k,r-2))-4 C(N-2k,r-3)]/C(N,r).

For fixed positive critical mu this attains the new upper bound asymptotically with e=4. The two leading binomial terms have the same critical limits as in the upper bound, and the last term divided by C(N-2,r-2) is O(r/N). This same switch is an actual matching-defect repair example: d=1 and h=0. At k=4 the triangle change vanishes but two four-cliques are still lost, an exact example of why the triangle report does not fully determine finite odds.

Direct clique enumeration checked k=4 through 10:

```js
const C=(n,j)=>{if(j<0||j>n)return 0;let a=1;for(let t=1;t<=j;t++)a=a*(n+1-t)/t;return a};
let counts=[];
for(let k=4;k<=10;k++){
const A=Array.from({length:2*k},(_,i)=>Array.from({length:2*k},(_,j)=>i!==j&&((i<k)===(j<k)||Math.abs(i-j)===k)));
const B=A.map(a=>a.slice());for(const [i,j] of [[0,1],[k+2,k+3],[0,k+2],[1,k+3]]) B[i][j]=B[j][i]=!B[i][j];
const cli=H=>{const a=new Array(2*k+1).fill(0);const f=(p,S)=>{a[S.length]++;for(let i=p;i<2*k;i++)if(S.every(j=>H[i][j]))f(i+1,S.concat(i));};f(0,[]);return a;};
const a=cli(A),b=cli(B); const z=a.map((v,j)=>v-b[j]);
if(!z.every((v,j)=>v===(j<3?0:2*C(k-2,j-2)-(j===3?4:0))))throw Error(k);
counts.push([k,z.slice(3,k+1)]);
}
console.log(counts);
```

This is a fixed-quota pair-selector estimate, not a prime adjacency or infinite Gilbreath result.
