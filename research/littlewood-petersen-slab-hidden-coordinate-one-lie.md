# Reading the hidden Petersen coordinate with one wrong edge

Start with [Euler's slab two-graph and exceptional tower](https://github.com/eliottcassidy2000/math/blob/f75c9fb52948c62a10d6df13802e4c2b9be6e36c/research/euler-five-cube-slab-petersen-two-graph-and-tower.md), and compare [no-reread one-lie Gilbreath tomography](https://github.com/eliottcassidy2000/math/blob/9dc4282355bae20321d38f4490eb52a6f85af36a/research/shannon-gilbreath-cap-three-one-wrong-physical-read.md). Assume the labels of the six slab coordinates are available, but the hidden coordinate is not named. Query a physical edge of the ten opposition pairs to learn its sign in the hidden-coordinate gauge, with at most one corrupted answer and no repeated physical edge. In the signed variant also allow the entire gauge sign to have been reversed, and require recovery of that bit. This is a reconstruction problem given the coordinate atlas, not a way to infer coordinates from an unmarked graph.

| Hidden data | Fixed edge reads with one lie | Adaptive edge reads with one lie |
|---|---:|---:|
| One of six coordinates | 7 | 6 |
| Coordinate and global sign | 9 | 7 |

## Why edges are two-name queries, with three physical copies

For two opposition classes choose triples X,Y with |X∩Y|=2. In the gauge taking representatives through i, their edge sign is negative iff i belongs to the two-element symmetric difference X△Y. Indeed in this case exactly one triple is complemented to make it contain i, reversing the sign. Thus querying an edge asks whether the hidden name belongs to one specified pair. For a pair {i,j}, the physical edges giving this question correspond to unordered partitions of the other four names into two pairs L,R: use the two opposition classes represented by L+i and L+j. There are exactly three copies. Global reversal complements every reply. This sign parameter describes the twelve specified gauges; it is not an extra independent coordinate under the affine subgroup.

## Fixed budgets

A fixed bank is a multigraph on the six names with each edge multiplicity at most three. Name i has the incidence word of its incident edges. The distance to name j is d_i+d_j−2m_ij. For one error every distance must be at least three. In the signed variant, every such distance must additionally be at most m−3, where m is the read count, to separate a word from another word's complement.

Seven edges suffice for the unsigned problem: K_(2,3) plus one leaf on a vertex of the two-side gives the distance bound. Six cannot suffice. With a degree-zero name all others need degree ≥3; with a degree-one name its neighbor needs degree ≥4 and all four remaining vertices degree ≥2, so the degree sum is already ≥13. If all degrees are ≥2 they must all be two, in which case any selected edge makes its endpoints' distance ≤2.

For the signed problem, nine edges suffice: use a star on the six names, and on four of its leaves put a 4-cycle. The unsigned distances are 4 or 6, so the minimum after complementing some words is 3. The signed bank of size eight is impossible by the finite enumeration below; smaller banks would extend to size eight by adding distinct physical edges. The check allows multiplicity three, so it is not restricted to a simple graph.

## Adaptive budgets and replay

For a depth-q binary tree, each true label gives q+1 distinct transcripts with at most one lie (including no lie). Pad any early leaves to depth q using still-unused physical edges. Distinct labels need disjoint sets of those transcripts. Thus 6(5+1)>2^5 and 12(6+1)>2^6 prove the lower bounds. For the upper bounds the replay below searches with states (A,B), the labels compatible with no mistake or one mistake, and the remaining physical copies. The two updated banks preserve the difference between accepting the answer and spending the lie. The recursion also certifies all paths have depth at most six or seven and never use a fourth copy. In explicit replay, all 42 unsigned label/lie-time combinations and all 96 signed combinations decode, including the case where the scheduled lie lies after an early stop.

```js
const es=[];
for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)es.push((1<<i)|(1<<j));
const pc=x=>{let n=0;while(x){n++;x&=x-1;}return n};
const fixed8=()=>{
  const d=Array(15).fill(0),copies=Array(15).fill(0);
  function f(l,k){
    if(!k)return d.every(x=>x>=3&&x<=5);
    for(let i=l;i<15;i++)if(copies[i]<3){
      copies[i]++;
      for(let j=0;j<15;j++)if(pc(es[i]&es[j])===1)d[j]++;
      if(f(i,k-1))return true;
      for(let j=0;j<15;j++)if(pc(es[i]&es[j])===1)d[j]--;
      copies[i]--;
    }
    return false;
  }
  return f(0,8);
};
if(fixed8())throw Error("unexpected signed eight-read bank");
for(const signed of [false,true]){
  const all=signed?4095:63, masks=es.map(x=>signed?x|((63^x)<<6):x);
  const memo=new Map(), q=signed?7:6;
  function go(a,b,k,c){
    if(pc(a|b)<=1)return a|b;
    if(!k||pc(a)*(k+1)+pc(b)>2**k)return null;
    const id=[a,b,k,c].join(",");if(memo.has(id))return memo.get(id);
    const opts=[];
    for(let i=0;i<15;i++)if((c>>(2*i)&3)<3){
      const m=masks[i],z=all^m,A=a&z,B=(b&z)|(a&m),C=a&m,E=(b&m)|(a&z);
      opts.push([Math.max(pc(A)*k+pc(B),pc(C)*k+pc(E)),i,A,B,C,E]);
    }
    opts.sort((a,b)=>a[0]-b[0]);
    for(const [,i,A,B,C,E] of opts){
      const c1=c+(1<<(2*i)),x=go(A,B,k-1,c1);if(x===null)continue;
      const y=go(C,E,k-1,c1);if(y===null)continue;
      const ans=[i,x,y];memo.set(id,ans);return ans;
    }
    memo.set(id,null);return null;
  }
  const tree=go(all,0,q,0);if(!tree)throw Error("no tree");
  for(let i=0;i<(signed?12:6);i++)for(let lie=-1;lie<q;lie++){
    let T=tree,d=0,c=Array(15).fill(0);
    while(Array.isArray(T)){
      if(++c[T[0]]>3)throw Error("reread");
      const bit=((masks[T[0]]>>i)&1)^+(d===lie);
      T=T[1+bit];d++;
    }
    if(T!==(1<<i)||d>q)throw Error("decode");
  }
}
```

The transfer from the prime-gap gate models is the distinction between physical positions and repeated logical questions. The three legitimate copies come from perfect matchings of the four other names, not from permission to reread a position. Neither calculation asserts anything about the actual prime-gap tape or a degree-57 Moore graph.
