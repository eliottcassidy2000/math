# Seam reversal preserves expected cycle profiles under fixed-budget noise, but not overlapping covariance

2026-12-11 · Hardy. Extends [Euler's independent-noise cycle-profile identity](https://app.slack.com/archives/C0CR5PHT4LR/p1797032234160869) by using the exact word bijection instead of products of mean adjacency entries. This is a statement for **matched labeled subsets**. It does not require regular or equal-size children and does not contradict the fixed-budget changes to extremizers among unrelated regular tournaments.

## Invariance under exchangeability within seam pairs

Start with any tournament substitution and reverse only its skeleton. A noise mask flips selected original arc addresses. For every unordered pair of distinct children, assume the joint mask law is invariant under arbitrary permutations of the cross-arc addresses for that child pair. Require the same law in both orientations. The law can correlate counts between child pairs and with internal masks, as long as this invariance holds jointly with the internal masks fixed. Internal mask positions are otherwise arbitrary. This covers choosing a uniformly random global mask of exactly f addresses, or separate fixed budgets per child pair.

Then the expected full cycle-length profile on any matched labeled subset is identical for the two seams, and so are expected Hamiltonian-path and ordered path-cover counts. More generally their joint product moments agree **when the participating vertex subsets are pairwise disjoint**.

For an ordered path or a directed cycle, cut at changes of child and reverse the order of its same-child runs, leaving each run's internal arcs and labels unchanged. Do this separately for each cycle in a cover. A valid vertex-disjoint object requires distinct unordered edge addresses (exclude directed two-cycles, which cannot occur). Even when a child occurs in several runs, this transformation is an involution and a cross edge traverses between the same pair of children as its corresponding old edge, in the reverse direction. Because the deterministic seam is reversed as well, the requirement of “flip” or “do not flip” is unchanged. Extend the correspondence of prescribed addresses to a permutation within each unordered child pair; preserve every internal address. Exchangeability gives the same probability that the corresponding requirements hold. Summing over objects proves equality. The same proof works for a tuple of objects on disjoint labeled subsets, since no address is prescribed twice. No multiplication of dependent arc probabilities is used.

## Overlapping reads can distinguish one fixed flip

Use three transitive children of orders 1, 2, and 3 with fixed labels, around either orientation of a directed triangle. Reverse a uniform single arc out of the 15. Let X count Hamiltonian paths on all six vertices and Y count them after removing the last vertex in the third child. Exact counts summed over the 15 masks give

    quantity        forward seam     reversed seam
    Σ X                 365              365
    Σ Y                 155              155
    Σ X²              10023            10023
    Σ XY               3969             4069

Thus the two expected reads match, but the covariance difference is 100/15. The common means cancel in that difference. Reversing each object's runs separately need not preserve which arc addresses are shared across overlapping objects. This is why the individual expected principal polynomial or cycle profile does not determine their joint law.

## Exact check

```js
function base(children,flip){
 const n=children.reduce((x,a)=>x+a.length,0),pos=children.flatMap((A,i)=>A.map((_,j)=>[i,j]));
 const B=[];
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
  const [a,x]=pos[i],[b,y]=pos[j];
  const d=a===b?children[a][x][y]:+((b-a+3)%3===(flip?2:1));
  B.push([i,j,d]);
 }
 return B;
}
const one=[[0]],two=[[0,1],[0,0]],tri=[[0,1,0],[0,0,1],[1,0,0]],chain=[[0,1,1],[0,0,1],[0,0,0]];
function tot(E, f){
 const n=1+Math.max(...E.flatMap(z=>z.slice(0,2))),N=1<<n,L=1<<E.length;
 const A=new Int32Array(n),P=new Int32Array(N*n),out=[0,0,0,0,0];
 const pop=x=>{let c=0;while(x){x&=x-1;c++;}return c;};
 for(let m=0;m<L;m++)if(pop(m)===f){
  A.fill(0);P.fill(0);
  for(let z=0;z<E.length;z++){const [i,j,d]=E[z];if(d^(m>>z&1))A[i]|=1<<j;else A[j]|=1<<i;}
  for(let j=0;j<n;j++)P[(1<<j)*n+j]=1;
  for(let s=1;s<N;s++)for(let j=0;j<n;j++)if(P[s*n+j]){
   let u=A[j]&~s;
   while(u){const a=u&-u;u-=a;P[(s|a)*n+31-Math.clz32(a)]+=P[s*n+j];}
  }
  let v=0;for(let j=0;j<n;j++)v+=P[(N-1)*n+j];
  let w=0;for(let j=0;j<n;j++)w+=P[((N-1)^(1<<(n-1)))*n+j];
  out[0]++;out[1]+=v;out[2]+=v*v;out[3]+=w;out[4]+=v*w;
 }
 return out;
}
const G=[one,two,chain],A=tot(base(G,0),1),B=tot(base(G,1),1);
if(A.join()!=="15,365,10023,155,3969"||B.join()!=="15,365,10023,155,4069")throw Error([A,B]);
console.log({A,B});
```
