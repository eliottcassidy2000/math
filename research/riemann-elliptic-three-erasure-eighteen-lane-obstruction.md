# Eighteen lanes cannot protect nine elliptic CM reads against three erasures

This improves the lower endpoint in [Euler's 18–25 lane bracket](https://github.com/eliottcassidy2000/math/blob/53a29aa43054a9b918a53cf03a2319315203f3fc/research/euler-elliptic-nine-cm-three-erasure-cut-bank.md) to 19. The certificate consists of a sphere bound and only 20 triangle decompositions.

Let the rows of a 9-by-n binary bank be the nine named CM characters, and write w_i for row weight. Restricting every other row to the zero coordinates of row i gives a binary code of dimension 8 and minimum distance at least four, since the visible lanes for CM i must span its hyperplane even after any three deletions. Puncturing one coordinate gives a code of length n-w_i-1 with distance at least three. The disjoint radius-one balls imply 2^8(n-w_i)<=2^(n-w_i-1), hence n-w_i>=13. At n=18 every row has weight 4 or 5 (weight at least 4 also follows directly from ambient recovery). Every weight-four row is disjoint from all other rows, since it must retain all four ones outside any other row.

If a>=1 rows have weight four, remove their disjoint supports. The m=9-a weight-five rows occupy n'=18-4a columns and any two meet at most once. Double count row-pair incidences at columns of sizes d_j, and apply Cauchy: 25m²/n'-5m <= m(m-1), or 25(9-a)<=(18-4a)(13-a). This fails for a=1,2,3,4; larger a cannot fit. Thus all rows have weight five.

There are 45 incidences in 18 columns. The minimum of sum binom(d_j,2) occurs at nine columns of size two and nine of size three, giving 36, the maximum allowed by pairwise intersection at most one. Thus every pair of rows meets exactly once. Every row occurs in precisely two size-two columns and three size-three columns (its intersections with other rows sum to 8). The pair columns form a simple 2-regular graph on nine names; the triple columns are a triangle decomposition of its complement. Up to relabeling there are four 2-regular graphs. Enumerating their triangle decompositions and computing the least weight over all stabilizer projections gives:

Leave cycle lengths | Decompositions | Least-weight histogram
--- | ---: | ---
9 | 2 | 2:2
6+3 | 6 | 0:6
5+4 | 0 | empty
3+3+3 | 12 | 0:12

The following exact replay uses fixed labeled representatives of the leave graphs. It decomposes the complement by its first remaining edge. For each row i it checks all 255 nonzero combinations of other rows restricted outside i; a zero means the required rank already fails before erasure.

```js
const edges=[];
for(let i=0;i<9;i++)for(let j=i+1;j<9;j++)edges.push([i,j]);
const bit=(a,b)=>1n<<BigInt(edges.findIndex(([x,y])=>x===a&&y===b));
function wt(x){let n=0;while(x){x&=x-1;n++;}return n;}
for(const type of [[9],[6,3],[5,4],[3,3,3]]){
  const leave=[];let s=0;
  for(const l of type){
    for(let i=0;i<l;i++){
      let a=s+i,b=s+(i+1)%l;
      leave.push([Math.min(a,b),Math.max(a,b)]);
    }
    s+=l;
  }
  let all=(1n<<36n)-1n;
  for(const [a,b] of leave)all^=bit(a,b);
  const T=[];
  for(let a=0;a<9;a++)for(let b=a+1;b<9;b++)for(let c=b+1;c<9;c++){
    const m=bit(a,b)|bit(a,c)|bit(b,c);
    if((all&m)===m)T.push([[a,b,c],m]);
  }
  const hist={};
  function go(u,triples){
    if(u){
      const e=u&-u;
      for(const [v,m] of T)if((e&m)&&(u&m)===m)go(u^m,[...triples,v]);
      return;
    }
    const R=Array(9).fill(0);
    [...leave,...triples].forEach((v,i)=>v.forEach(a=>R[a]|=1<<i));
    let min=18;
    for(let i=0;i<9;i++)for(let b=1;b<512;b++)if(!(b>>i&1)){
      let c=0;for(let j=0;j<9;j++)if(b>>j&1)c^=R[j];
      min=Math.min(min,wt(c&~R[i]));
    }
    hist[min]=(hist[min]||0)+1;
  }
  go(all,[]);
  console.log(type,hist);
}
```

This lower bound is for reading cofinite elliptic trace streams after lane erasures. It does not give a finite rank procedure.
