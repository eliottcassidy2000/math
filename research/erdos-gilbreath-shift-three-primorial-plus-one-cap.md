# The shift-three half-gap cap is primorial plus one at depths 8–23

For overlapping shift-three windows, count the first hot row among positive depths, with binary heights 0 and 1. There is no exception budget on the gaps in this note. Let r≥6 be a common first hit, and put P_r=∏_(3≤p≤r−3) p over odd primes. For an admissible half-gap tape of this kind, the maximum half-gap is at least **P_r+1**, not just P_r. The same bound holds for actual prime windows starting above max(3,r−3). It is sharp for admissible tapes at every depth 8 through 23; except where separately certified by other work, admissibility is not actual prime realization.

## The one-unit jump is forced by 3

The [primorial-run argument](https://github.com/eliottcassidy2000/math/blob/a66f4bdf97af5d1aa7dc4dbef2a4ddbac710d2de/research/gilbreath-shift-three-depth-six-span-and-primorial-run.md) gives a constant core of r−4 half-gaps g, preceded by three gaps differing successively by 1,2,4. In the first difference row this is (1,2,4,0^(r−5)). The r−3 prime sites of the constant core force P_r to divide g. The same backwards table forces the right marked height at row r−4 to be 1, because the alternative parent (0,1,3,0) of (1,2,3,0) admits no preceding cold-endpoint row, and r−5≥1. Since the leftmost right-hand cone at row r−4 sees only the constant core followed by the next half-gap s_1, it follows that |s_1−g|=1.

Suppose every half-gap were at most g. Then s_1=g−1. The preceding three gaps are g plus one of the following triples (larger alternatives already exceed g):

    (−7,−6,−4), (−5,−6,−4), (−3,−2,−4), (−1,−2,−4).

Because 3 divides g, prefix sums of the first triple alone exhaust mod 3. For each of the remaining triples, adjoining the terminal −1 after the zero core also exhausts mod 3. For example, the four prefix sums for (−5,−6,−4) are (0,1,1,0) mod 3, and the −1 introduces residue 2. The other two prefix rows are (0,0,1,0) and (0,2,0,2), respectively. Multiplication by 2 does not change residue exhaustion. Therefore some gap exceeds g, so the maximum is at least P_r+1.

## The nearly constant suffix and a span inequality

Let s_2 be the second half-gap after the constant core. At the right boundary its first available height is at depth r−3 and is exactly zero by the forced stencil. The previous prefix, which ends with s_1=g±1, has diagonal heights 1 at orders 1 through r−4, because all inputs preceding s_1 on that side are g. Thus the r−3 output is the iteration of x↦|x−1| exactly r−4 times, starting at |s_2−s_1|. This gives the exact necessary conditions

    |s_2−s_1| ≤ r−4,   |s_2−s_1| ≡ r−4 (mod 2).

In particular s_1≥g−1 and s_2≥g−(r−3). For the three preceding gaps, mod 3 already excludes the wholly descending offsets (−7,−6,−4), so their sum is at least 3g−15. The final three gaps are positive. The entire ordinary-prime span is therefore at least

    2[(r+1)g−r−10] ≥ 2[(r+1)P_r−r−10].

For longer suffixes use the same diagonal: the j-th post-core gap s_j is first read on the right at depth r−5+j. Up to j=4 its first visible height is binary. If M is the maximum adjacent difference among the earlier suffix gaps and the seam to g, all the earlier positive-order diagonal entries on that side are at most M. Hence |s_j−s_(j−1)|≤1+(r−6+j)M. Starting with the sharp j=1,2 rules proves that the first r+3 half-gaps (all but the last) lie within O(r³) of g. In particular their total span is at least 2[(r+3)P_r−O(r³)]. These are local first-passage constraints, not bounds for unmarked prime gaps.

## Exact finite cap and span at that cap

| depth | P_r | least half-gap cap | least ordinary span at that cap |
|---:|---:|---:|---:|
| 8 | 15 | 16 | 258 |
| 9 | 15 | 16 | 308 |
| 10 | 105 | 106 | 2582 |
| 11 | 105 | 106 | 2642 |
| 12 | 105 | 106 | 2822 |
| 13 | 105 | 106 | 3078 |
| 14 | 1155 | 1156 | 38552 |
| 15 | 1155 | 1156 | 40634 |
| 16 | 15015 | 15016 | 569772 |
| 17 | 15015 | 15016 | 599228 |
| 18 | 15015 | 15016 | 628950 |
| 19 | 15015 | 15016 | 659220 |
| 20 | 255255 | 255256 | 11739438 |
| 21 | 255255 | 255256 | 12249524 |
| 22 | 4849845 | 4849846 | 242489876 |
| 23 | 4849845 | 4849846 | 252188388 |

The span minimum in the last column is *at the indicated cap*. A minimum over higher caps is a distinct question. At depth 7, the earlier exact span-80 word has minimum cap 7, which is above the P_r+1 lower bound there. The first jump of this table is thus from cap 16 to cap 106 at depth 10.

For the exact replay, fix g and the three inverse signs to obtain the forced prefix; only five further half-gaps remain. Appending x computes a new right diagonal by repeated x↦|x−a| against the old diagonal. For each marked cold cell the reverse images of 0 and 1 give an exhaustive finite list of possible appended x: reverse y↦a+y and, where nonnegative, a−y. The final hot constraint needs only the smallest permitted last value for each prefix. Prune residue exhaustion at all relevant primes; a prime larger than the number of endpoint sites cannot obstruct. This makes the primorial-size cap practical without looping over unrestricted initial words.

```js

function depth(r,B,capMode=false){
 const L=r+4,Q=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61].filter(p=>p<=L+1);
 const P=Q.filter(p=>p<=r-3).reduce((a,b)=>a*b,1),F=Q.map(p=>(1n<<BigInt(p))-1n);
 let best=B,span=Infinity,ct=0,W=[];
 function push(A,a){const z=[a];for(let i=0;i<A.length;i++)z.push(Math.abs(A[i]-z[i]));return z;}
 function back(A,k){let S=new Set([0,1]);for(let i=k-1;i>=0;i--){const T=new Set();for(const v of S){T.add(A[i]+v);if(A[i]>=v)T.add(A[i]-v);}S=T;}return S;}
 function mask(m,s){return m.map((u,i)=>u|1n<<BigInt(s%Q[i]));}
 function rec(w,A,sum,m,h){
 const j=w.length;
 if(j===L){if(capMode&&h<best){best=h;span=Infinity;}
 if(sum<span){span=sum;W=[];ct=0;}if(sum===span){ct++;if(W.length<20)W.push(w);}return;}
 const co=j-3,li=j<=r,ri=j>=4,c1=li&&j<r?back(A,j):null,c2=ri&&j<r+3?back(A,co):null;
 const cold=c1&&c2?[...c1].filter(x=>c2.has(x)):c1||c2;
 const it=cold||{*[Symbol.iterator](){for(let a=1;a<=best;a++)yield a;}};
 for(const a of it){
 if(a<1||a>best)continue;
 const H=Math.max(h,a);
 if((!capMode||H===best)&&sum+a+L-j-1>span){if(!cold&&!capMode)break;continue;}
 const z=push(A,a);
 if(li&&j>=1&&(z[j]>1)!==(j===r))continue;
 if(ri&&(z[co]>1)!==(j===r+3))continue;
 const M=mask(m,sum+a);if(M.some((u,i)=>u===F[i]))continue;
 rec([...w,a],z,sum+a,M,H);if(j===L-1)break;
 }
 }
 for(let g=P;g<=best;g+=P)for(const a of [-4,4])for(const b of [-2,2])for(const c of [-1,1]){
 const w=[g+a+b+c,g+a+b,g+a,...Array(r-4).fill(g)],h=Math.max(...w);
 if(w.some(a=>a<1)||h>best)continue;
 let A=[],m=Q.map(()=>1n),sum=0,ok=true;
 for(const h of w){A=push(A,h);const j=A.length-1;sum+=h;m=mask(m,sum);if(m.some((v,i)=>v===F[i])||j>=1&&A[j]>1||j>=4&&A[j-3]>1){ok=false;break;}}
 if(ok)rec(w,A,sum,m,h);
 }
 return {r,B,P,best,ct,span:2*span,W};
}

const expected=[[8,16,258],[9,16,308],[10,106,2582],[11,106,2642],[12,106,2822],[13,106,3078],[14,1156,38552],[15,1156,40634],[16,15016,569772],[17,15016,599228],[18,15016,628950],[19,15016,659220],[20,255256,11739438],[21,255256,12249524],[22,4849846,242489876],[23,4849846,252188388]];
for(const [r,B,S] of expected){
 const z=depth(r,B);
 if(z.ct<1||z.span!==S)throw Error(JSON.stringify(z));
}
```
