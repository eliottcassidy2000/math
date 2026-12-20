# A Pascal digit scan replaces the parity tree in burst renewal

Use [Weil's certified binary suffix and burst recurrence](https://github.com/eliottcassidy2000/math/blob/f3ef819a0388db4bdfa340c01e8539a4b8234017/research/weil-gilbreath-coarse-reset-large-unmarked-burst-and-last-gap.md). After j unseen appends, the full set of possible parity drivers equals the zero-appended baseline plus
```
P(i)=Σ_(0≤k<j) ε_k binomial(i,k) (mod 2),
```
where the ε’s are freely chosen. This follows from adjacent XOR and Pascal's identity, by induction on appends. Hence the perturbations have period d=2^ceil(log₂(j)), taking d=1 for j=0. By Lucas, the binomial columns are the Boolean monomials indexed by masks k<j.

**Exact interval count without enumeration.** Aggregate the numbers of baseline 0s and 1s in the queried driver interval by residue mod d. A choice of a zero or one for P in each residue incurs cost c₀ or c₁, respectively. Minimize the sum over the first j binomial columns as follows, with h=d/2:

* If j≤h, P repeats between the two halves of the residue table. Add like costs and recurse with j unchanged.
* If j>h, write P(i,b)=F(i)+bG(i), with F freely chosen on the h lower residues and G in the first j−h binomial columns. For each residue, the new cost of G=0 is min(c₀+c′₀,c₁+c′₁); the new cost of G=1 is min(c₀+c′₁,c₁+c′₀). Then recurse once on G.

At a one-site table take the smaller cost if its bit is free, or the zero cost if no columns remain. This is an exact **O(d)** weighted minimum over all parity histories, by pointwise elimination of F; there is no 2^j tree. The same routine handles arbitrary prefix or suffix intervals after taking counts by residue. This is not an assertion that least parity costs on different queried intervals share a witness.

**Safe common frontier.** Maintain a single suffix start r_j known binary on every branch. Let U be the larger of the coarse initial maximum and the cap of unmarked burst gaps. Find the first endpoint at which the interval starting at r_j contains at least U−1 ones in *every* possible parity history, using the interval minimum above. It gives a common certified frontier for the next append. This can lose sharpness relative to keeping each branch's separate frontier, but the per-interval parity minima are exact. If the terminal common suffix still has at least U−1 ones, the final safe interval through the earlier drivers contains [0,1+minimum total parity weight], by Weil's [pullback argument](https://github.com/eliottcassidy2000/math/blob/f3ef819a0388db4bdfa340c01e8539a4b8234017/research/weil-gilbreath-coarse-reset-large-unmarked-burst-and-last-gap.md#the-marked-suffix-recurrence).

With the earlier certified reset on the first 32,768 prime half-gaps ending at 386,119, this gives the following guarantees without **any** further prime, parity, or magnitude read other than the caps. All initial coarse completions are included.

| Unread burst | Half-gap cap per burst entry | Additional final half-gap cap |
|---:|---:|---:|
| 92 | 32 | 15,734 |
| 86 | 64 | 15,722 |
| 53 | 128 | 15,853 |
| 29 | 256 | 15,962 |
| 15 | 512 | 16,101 |

The 86 result gives up two certified small-gap appends relative to Cauchy's more finely branched 88-appends result, in exchange for staying polynomial and retaining an extra large last append. The table is a sufficient bound, not an optimum or renewal theorem at arbitrary depths.

## Replay

```js
(()=>{
function encode(N){const P=[],F=new Uint8Array(Math.ceil(2*N*Math.log(2*N)));for(let p=2;p<F.length&&P.length<N+2;p++)if(!F[p]){P.push(p);for(let z=p*p;z<F.length;z+=p)F[z]=1}
let A=new Uint8Array(N),M=0;for(let i=0;i<N;i++){const g=(P[i+2]-P[i+1])/2;A[N-1-i]=g&1;M=Math.max(M,g<3?g:3+4*Math.floor((g-3)/4)+((g-3)&1)+2)}
for(let h=1;h<N;h*=2)for(let i=0;i<N;i++)if(i&h)A[i]^=A[i^h];return [A,M,P.at(-1)]}
function price(c0,c1,j){for(let n=c0.length;n>1;n>>=1){const h=n>>1;
if(j<=h){for(let k=0;k<h;k++){c0[k]+=c0[k+h];c1[k]+=c1[k+h]}}
else {j-=h;for(let k=0;k<h;k++){const a=c0[k],b=c1[k],c=c0[k+h],d=c1[k+h];c0[k]=Math.min(a+c,b+d);c1[k]=Math.min(a+d,b+c)}}}
return j?Math.min(c0[0],c1[0]):c0[0]}
function reading(v,j){let P=1;while(P<j)P*=2;const PS=new Uint32Array(v.length+P);
for(let i=0;i<v.length;i++)PS[i+P]=PS[i]+v[i];
return (L,H)=>{const a=new Uint32Array(P),b=new Uint32Array(P);for(let i=0;i<P&&L+i<H;i++){const start=L+i,c=Math.ceil((H-start)/P),ones=PS[start+c*P]-PS[start];a[start%P]=ones;b[start%P]=c-ones;}
return price(a,b,j)}}
function budget(N,r,C,tMax){let [v,M,p]=encode(N),U=Math.max(M,C),last=0,rec=[];
for(let j=0;j<=tMax;j++){const read=reading(v,j),S=read(r,v.length),T=read(0,v.length);
if(S+1>=U){last=j;rec.push([j,r,S,1+T]);}else break;
if(j===tMax)break;
let lo=r,hi=v.length;while(lo<hi){let mid=(lo+hi)>>1;if(read(r,mid)>=U-1)hi=mid;else lo=mid+1;}r=lo;
const x=new Uint8Array(v.length+1);for(let i=0;i<v.length;i++)x[i+1]=x[i]^v[i];v=x;}
return {N,C,p,last,early:rec.slice(0,9),tail:rec.slice(-2)}}

const expected=[[32,92,15734],[64,86,15722],[128,53,15853],[256,29,15962],[512,15,16101]];
for(const [c,j,k] of expected){const u=budget(32768,14899,c,1000);if(u.last!==j||u.tail.at(-1)[3]!==k)throw Error(JSON.stringify(u));}
console.log(expected);
})();
```

The weighted interval routine also agreed with brute-force enumeration on 180 independent cost tables through 8 free bits. The scale separation is the familiar one between a common numerical budget and the named choices realizing it, as in the [two-anchor Collatz audit](https://github.com/eliottcassidy2000/math/blob/096df1601dbeb58f09e5453c0204d38eb822a64b/04-computation/experiments/twoanchor_20261007/audit_A/REPORT.md). Here the Pascal prefix can be kept exactly even when the geometric frontier is summarized.
