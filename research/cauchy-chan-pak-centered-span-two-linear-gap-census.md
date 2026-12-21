# Linear sweep for centrally placed span-two repairs

Use the [scalar span-two surgery and complete width window](https://github.com/eliottcassidy2000/math/blob/9c820c3b10317364a95ec254245424f922c06fe2/research/cauchy-chan-pak-span-two-closed-surgery-and-width-law.md). For a chain of length m with the reversed arc around its middle triangle, take l=floor((m−3)/2) exterior vertices on the left and k=m−3−l on the right, up to converse. Strongness for this central family is exactly that the first and last chain marks are 1 and 0. Let a be the binary word on the left and b the binary value of the right word after complement and reversal, so both have leading 1. Let s∈{1,2} be the number of marks equal to 1 on the triangle.

The Hamilton path count simplifies to

    H=5+6(Q(a)+Q(b))+12ab+3((3−s)a+s b)+(3−s)(a mod 2)+s(b mod 2).

Here Q on a nonnegative integer uses its binary word (leading zeros do not matter), with Q(2x)=Q(x)+ceil(x/2) and Q(2x+1)=Q(x). This count depends only on s, not on which local marks are ones, as also follows by rotating the directed triangle. The displayed expression follows from the scalar surgery formula by expanding the original Q across the three pieces: the cross-shore term of Q is 4ab, the two shore/triangle terms use weights ceil(a/2),a,2a and 2b,b,ceil(b/2), and Q(uvw)+w−u=1 for s=1 or 2. Replacing the two end flags by 1−(a mod 2),1−(b mod 2) yields the expression.

## Both shores now move monotonically

An increment from even integer x to x+1 loses ceil(x/4) in Q. An increment from odd x to x+1 strictly increases Q: write the old word as a prefix followed by zero and a nonempty terminal string of ones; flipping this zero to one and the ones to zeros at least recovers the old final-zero contribution from the first new trailing zero alone. Thus the negative part of any Q increment is at most ceil(x/4).

At the centered widths 2r+1,2r+2,2r+3, both a and b are at least N/4 and less than N, for N=2^r. Incrementing either in the formula therefore raises H by at least 12(N/4)−6ceil(N/4) apart from a positive linear-plus-parity increment. The lower bound is proportional to N. Since the interval length is 3N/2, each fixed a gives at most one interior b for each (m,s). As a increases, the largest eligible b never increases, so a single pointer enumerates the bank in O(N) arithmetic, including the one-apex mark table via its own bimonotone sweep. Unmarked triangle cases s=0,3 are excluded from this bank.

## Exact centered census

Raw counts distinguish s and both named shore values; repairs count distinct gap counts absent from every one-apex width.

| r | gap values | one-apex | new centered repairs | raw at 2r+1 | raw at 2r+2 | raw at 2r+3 |
|---:|---:|---:|---:|---:|---:|---:|
| 5 | 23 | 11 | 2 | 4 | 2 | 0 |
| 6 | 47 | 26 | 3 | 10 | 3 | 0 |
| 7 | 95 | 48 | 7 | 8 | 4 | 0 |
| 8 | 191 | 93 | 18 | 32 | 15 | 0 |
| 9 | 383 | 177 | 36 | 48 | 40 | 0 |
| 10 | 767 | 371 | 63 | 120 | 79 | 0 |
| 12 | 3071 | 1549 | 221 | 434 | 257 | 0 |
| 16 | 49151 | 24549 | 3629 | 6592 | 4759 | 0 |
| 20 | 786431 | 393514 | 58623 | 106280 | 75555 | 0 |

At r=20 there is a prime-count example **2,199,026,419,099** with (m,s,a,b)=(41,1,349565,524228), so an ordered product of two nontrivial path counts cannot explain it. The graph is strong because it includes the cycle apex → first chain vertex → … → last chain vertex → apex; the only reversal is at distance two, leaving all consecutive spine arcs intact. Trial division certifies primality of the *count*, not of any unrelated prime tape. The two-apex class here is certified by deleting the apex and one vertex of the local triangle. This strongly connected count is excluded from every one-apex tournament by the complete gap compiler. No claim of all two-apex coverage follows from the centered census.

```js
const solve=r=>{
const N=2**r,Lo=2*N*N+3*N+1,Hi=2*N*N+9*N/2+1,len=(Hi-Lo)/2-1,one=new Uint8Array(len),bank=new Uint8Array(len),Q=new Int32Array(N);
for(let n=1;n<N;n++){const u=n>>1;Q[n]=Q[u]+(n&1?0:((u+1)>>1));}
const M=N/2,R=new Int32Array(M),J=new Int32Array(M),L=3*N/2,U=9*N/4;
for(let n=1;n<M;n++){const u=n>>1;R[n]=R[u]/2+(n&1)*M/2;J[n]=J[u]+(n&1)*Math.ceil(u/2);}
for(let z=0;z<=1;z++){let x=0;for(let y=0;y<M;y++){const f=x=>N*(x-y)-R[x]+R[y]-x*y-J[x]-J[y]-z*(((x+1)>>1)+((y+1)>>1));while(x<M&&f(x)<=L)x++;for(let j=x;j<M;j++){let k=f(j);if(k>=U)break;one[k-L-1]=1;}}}
const tally=[];let tests=0,shown=null,prime=null;
for(let m=2*r+1;m<=2*r+3;m++){const l=(m-3)>>1,k=m-3-l,a0=2**(l-1),a1=2*a0,b0=2**(k-1),b1=2*b0;let newCt=0,raw=0;
for(let s=1;s<=2;s++){let b=b1-1;for(let a=a0;a<a1;a++){
 const f=b=>5+6*(Q[a]+Q[b])+12*a*b+3*((3-s)*a+s*b)+(3-s)*(a&1)+s*(b&1);
 while(b>=b0&&f(b)>=Hi)b--;
 for(let t=b;t>=b0;t--){const h=f(t);if(h<=Lo)break;raw++;const i=(h-Lo)/2-1;if(!one[i]&&!bank[i]){bank[i]=1;newCt++;if(!shown)shown={m,s,a,b:t,h};if(!prime){let ok=true;for(let p=3;p*p<=h;p+=2)if(h%p===0){ok=false;break;}if(ok)prime={m,s,a,b:t,h};}}}
 }}tally.push([m,raw,newCt]);}
return {r,len,one:one.reduce((a,b)=>a+b,0),repair:bank.reduce((a,b)=>a+b,0),tally,shown,prime};
};
const r=solve(20);
if(r.one!==393514||r.repair!==58623||r.prime.h!==2199026419099)throw Error("census");
```
