# Exact deletion cost for a power-of-two Gilbreath parity run

This complements [the linear-time sign-edit decoder](https://github.com/eliottcassidy2000/math/blob/ea960503c6abcbe97c8e6e72241b44207fd868fd/research/ramanujan_gilbreath_linear_time_parity_run_distance_20261215.md) and the [sparse splice obstruction](https://github.com/eliottcassidy2000/math/blob/330e54cc4623886d52d0d33485cf38d725a75e41/research/gilbreath_sparse_wheel_splices_capped_gap_barrier_20261215.md). Instead of flipping residue bits or inserting wheel-admissible substitutes, remove actual primes from a fixed observed block. Every retained address remains a genuine prime and stays in order. This changes the tape, so failure or success below is not a wall statement for unedited consecutive primes.

## Exact test, with a physical gap bound if wanted

For odd primes write x_i=(p_i−1)/2 mod 2. Parity of the row obtained after q absolute differences of (p_i−1)/2 is (1+shift)^q x, since signs disappear mod 2. For q a power of two this is x_i+x_(i+q). Equivalently it is parity at depth q−1 when starting with the half-gap row. So a retained 2q-prime block has q constant output bits c iff its two q-sign halves match after complementing the second by c.

Take a source window of 2q+k consecutive primes. To retain exactly 2q, search cuts q≤s≤q+k. For each cut compute longest common subsequence (LCS) of the two sign words, complementing the second if c=1. A cut succeeds iff this LCS has length ≥q. Forward: the selected two halves define a cut and a common word. Reverse: match q letters from any such common word and retain their actual primes. Deletions at the ends are allowed and charged. This splits the constrained problem into *two ordered choices with shared signs*, rather than assigning a cost to each modular sign independently.

If there is also a cap on the largest retained consecutive prime gap, keep pair indices (i,j) and the first right index f as state, separately for each cut and count of retained pairs. Advance both indices with the correct sign relation, and minimize the maximum of the earlier cost and the two actual successive-prime-coordinate distances. At q pairs, also charge the seam p_f−p_i. Since the state retains exactly the quantities needed for future transitions and cost is monotone under max, this recurrence gives the exact minimum cap. The seam cannot be checked from two independent LCS lengths.

## Finite results on actual prime addresses

First 20,000 starts on consecutive odd primes, zero-based from 3. All windows were filled by a sieve through 300,000.

| run length q | parity c | least deletions k | number of starts at that budget | least retained gap cap across them |
|---:|---:|---:|---:|---:|
| 32 | 0 | 6 | 10 | 28 |
| 32 | 1 | 5 | 1 | 36 |
| 64 | 0 or 1 | >8 | 0 at ≤8 | not tested |

At q=32 and parity 0 a cap-optimal window starts at 3,371. It deletes 3,391; 3,457; 3,461; 3,511; 3,607; 3,761. For parity 1 the window starts at 83,639 and deletes 83,843; 83,911; 83,921; 83,939; 84,221. Their inter-half seams are 3,659→3,671 and 84,089→84,121. The gap costs above refer to the retained tape, not the displacement between replaced primes. The test is pointwise and exact in each finite window, but does not extrapolate a deletion bound to arbitrarily large prime starts.

## Replay (JavaScript)

```js
const Z=new Uint8Array(300000),p=[];
for(let x=2;x<Z.length;x++)if(!Z[x]){if(x>2)p.push(x);for(let j=x*x;j<Z.length;j+=x)Z[j]=1;}
const b=p.map(x=>x>>1&1);
function lcs(a,s,L,c){
 const mask=[0n,0n];
 for(let j=s;j<L;j++)mask[b[a+j]]|=1n<<BigInt(j-s);
 let d=0n;
 for(let i=0;i<s;i++){const u=d|mask[b[a+i]^c];d=u&~(u-((d<<1n)|1n));}
 let k=0;for(;d;d&=d-1n)k++;return k;
}
function hits(q,k,c){const ans=[],L=2*q+k;for(let a=0;a<20000;a++)for(let s=q;s<=q+k;s++){
 if(lcs(a,s,L,c)>=q){ans.push(a);break;}
}return ans;}
function cap(a,q,k,c){
 const T=p.slice(a,a+2*q+k),L=T.length,g=(i,j)=>(((T[i]^T[j])>>1)&1)===c;let ans=Infinity;
 for(let s=q;s<=q+k;s++){
  let D=new Map;
  for(let i=0;i<=s-q;i++)for(let j=s;j<=L-q;j++)if(g(i,j))D.set([i,j,j].join(),0);
  for(let h=1;h<q;h++){
   const E=new Map;
   for(const [K,v] of D){
    const [i,j,f]=K.split(",").map(Number);
    for(let ii=i+1;ii<=s-q+h;ii++)for(let jj=j+1;jj<=L-q+h;jj++)if(g(ii,jj)){
     const B=Math.max(v,T[ii]-T[i],T[jj]-T[j]),K2=[ii,jj,f].join();
     E.set(K2,Math.min(E.get(K2)??Infinity,B));
    }
   }
   D=E;
  }
  for(const [K,v] of D){const [i,,f]=K.split(",").map(Number);ans=Math.min(ans,Math.max(v,T[f]-T[i]));}
 }
 return ans;
}
for(const [c,k,want,expectedCap] of [[0,6,10,28],[1,5,1,36]]){
 if(hits(32,k-1,c).length)throw Error("too few deletions");
 const a=hits(32,k,c);
 if(a.length!==want||Math.min(...a.map(j=>cap(j,32,k,c)))!==expectedCap)throw Error([c,a]);
}
if(hits(64,8,0).length||hits(64,8,1).length)throw Error("q64");
```
Checking only the highest excluded deletion budget is sufficient: if a shorter window at a given start contains a valid retained block, appending more primes and deleting the extras preserves it.
