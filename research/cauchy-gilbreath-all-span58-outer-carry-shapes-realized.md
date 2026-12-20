# Every span-58 minimizing outer carry shape occurs on actual primes

[Lagrange proved the global minima 58, 50, 58](https://github.com/eliottcassidy2000/math/blob/851ce55ca401280fd8cce47cfa60454800836679/research/lagrange-gilbreath-all-three-second-carry-global-minima.md) for single-slot second-carry changes at depth seven. At span 58 there are exactly **four** unordered shape pairs that switch one outer slot while matching the full lower aggregate ledger: two for each slot. Every one of those four shapes is realized by two actual consecutive-prime windows with matching pointwise mod-16 marks. Thus neither of the two witnessed minimal outer-slot arrangements is unique.

| slot | relative offsets in first window | relative offsets in second window | first start | second start |
|---|---|---|---:|---:|
| (2,3) | 0,4,6,16,18,24,28,30,58 | 0,4,6,16,18,24,28,46,58 | 577985113 | 4324418233 |
| (0,3) | 0,4,6,18,36,40,48,54,58 | 0,4,6,34,36,40,48,54,58 | 890412793 | 1170327673 |
| (2,3) | 0,4,10,16,18,24,28,30,58 | 0,4,10,16,18,24,28,46,58 | 109088113 | 1542799873 |
| (0,3) | 0,4,10,18,22,24,52,54,58 | 0,4,10,18,22,40,52,54,58 | 5882619709 | 779910349 |

The first two witnesses independently reproduce Lagrange's pairs. The last two are different shapes. In each of the four pairs exactly one relative prime moves, by 16. Each closed interval is verified by trial division of every odd site. The two starts in each row are congruent mod 16, so their relative offset agreement mod 16 gives agreement of the absolute prime residues.

## Why the list is complete

Above starting prime 7 each shape must omit at least one residue class modulo each of 3,5,7. Enumerate all nine-site shapes at half-span 29 passing that necessary wheel. The starts 3,5,7 have spans 26,26,30 for their first nine primes and do not enter; start 2 cannot share its first residue with another prime. At span 58 the wheel gives 8,248 shapes, grouped by (half-gap word mod 8, linear term mod 16, zero-carry sum mod 8, one-carry sum mod 4). Examine every pair of shapes within each group, not just the representative of each parity mask. Requiring a one-bit change at either outer slot leaves exactly the four displayed shape pairs. The prime witnesses make the wheel classification exact at this span. This is an interior result; it does not concern the prime-2 wall.

```javascript
const classify = ()=>{const primes=[3,5,7],x=[0],ps=[1,1,1],B=[[1]],groups=new Map();for(let n=1;n<=7;n++)B.push(Array.from({length:n+1},(_,i)=>(B[n-1][i]||0)+(B[n-1][i-1]||0)));let total=0;
function marks(p){let g=p.slice(1).map((v,j)=>(v-p[j])/2),key=g.map(v=>v&7).join(),L=g.reduce((s,v,i)=>s+v*B[7][i]*(-1)**(7-i),0),r=g,S=[0,0,0],F=[];for(let t=0;t<7;t++){let b=[],n=6-t;for(let i=0;i<=n;i++){let c=B[n][i],v=0;while(!(c&1))v++,c>>=1;let d=r[i+1]-r[i],f=Math.max(0,-d);S[v]+=(-1)**(n-i)*c*f;if(v===2)F.push(f);b.push(Math.abs(d))}r=b}return {key:[key,L&15,S[0]&7,S[1]&3].join(':'),L,S,F,apex:r[0]}}
function dfs(M){if(x.length===8){let V=M.map((v,i)=>v|(1<<(29%primes[i])));if(V.some((v,i)=>v===(1<<primes[i])-1))return;const p=[...x,29].map(x=>2*x),v=marks(p);let l=groups.get(v.key)||[];l.push([p,v]);groups.set(v.key,l);total++;return}for(let y=x.at(-1)+1;y<=29-(9-x.length);y++){let V=M.map((v,i)=>v|(1<<(y%primes[i])));if(V.some((v,i)=>v===(1<<primes[i])-1))continue;x.push(y);dfs(V);x.pop()}}dfs(ps);
let out=[];for(const l of groups.values())for(let i=0;i<l.length;i++)for(let j=0;j<i;j++){let [a,m]=l[i],[b,n]=l[j],diff=m.F.map((v,k)=>(v^n.F[k])&1),which=diff.indexOf(1);if(diff.reduce((a,b)=>a+b,0)===1&&(which===0||which===2))out.push([which,a,b])}return {total,out}};
const res=classify();
if(res.total!==8248 || res.out.length!==4)throw Error("shape census");
const witnesses = [[[577985113,4324418233],[0,4,6,16,18,24,28,30,58],[0,4,6,16,18,24,28,46,58]],[[890412793,1170327673],[0,4,6,18,36,40,48,54,58],[0,4,6,34,36,40,48,54,58]],[[109088113,1542799873],[0,4,10,16,18,24,28,30,58],[0,4,10,16,18,24,28,46,58]],[[5882619709,779910349],[0,4,10,18,22,24,52,54,58],[0,4,10,18,22,40,52,54,58]]];
function prime(n){if(n<2)return false;if(n%2===0)return n===2;for(let d=3;d*d<=n;d+=2)if(n%d===0)return false;return true;}
for(const [[a,b],A,B] of witnesses){
 if(a%16!==b%16)throw Error("start marks");
 if(!res.out.some(([,X,Y])=>(X.join()===A.join()&&Y.join()===B.join())||(X.join()===B.join()&&Y.join()===A.join())))throw Error("shape");
 for(const [n,P] of [[a,A],[b,B]]) if(Array.from({length:30},(_,i)=>2*i).filter(j=>prime(n+j)).join()!==P.join())throw Error("prime list");
}
```
