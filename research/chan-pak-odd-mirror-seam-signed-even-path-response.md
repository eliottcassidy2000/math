# Signed even-path response works with a middle vertex too

Let α be an involutive anti-automorphism of a tournament T, choose a swapped pair with arc v→w, and let T' reverse that arc. Count simple positive even-length paths E(x,y) from x to y after deleting the arc. Then, with either even or odd tournament order,
```
H(T')−H(T) ≡ 2(E(v,w)−E(w,v)) (mod 8).
```
At even order both counts are even, and this is the [unsigned test](https://github.com/eliottcassidy2000/math/blob/6276375ac6bbe0dcab14500dc153f62b1288807a/research/chan-pak-even-mirror-seam-local-path-mod-eight.md). With a middle vertex the counts can be odd and their signs must be distinguished.

By the [odd-order mirror formula](https://github.com/eliottcassidy2000/math/blob/8fe2d468be1aad052b2daef35bb4bfd5fb6dd0cc/research/littlewood-chan-pak-full-count-mod-eight-intersecting-mirror-cycles.md) from the [Grinberg–Stanley expansion](https://arxiv.org/html/2307.05569#S7), the variable contributions are 2 per individually fixed odd cycle and 4 per intersecting distinct pair of odd cycles that are mirror mates. For cycles using the seam, the mirror preserves that seam as an arc, so distinct mates always intersect. Hence summing the variable contributions gives 2 per *literal* odd cycle through the seam whether fixed or paired. Cycles through the seam that was removed were counted by E(w,v), those through the new seam by E(v,w). Cycles off the seam contribute equally before and after. In particular a change of 2 modulo four is equivalent to opposite parities of the two endpoint-local even-path counts. This is a residue test, not a realization theorem for prescribed full counts.

The deterministic sample below checks both sides against a full path DP for 800 reversals, with at least one occurrence of each even residue difference modulo eight:
```js
console.log((function(){let seed=123450, bit=()=>((seed=(1664525*seed+1013904223)>>>0)>>>31);let seen={},checks=0;for(let m=1;m<=4;m++)for(let t=0;t<80;t++){const n=2*m+1,c=n-1,Q=1<<n,A=Array.from({length:n},()=>Array(n).fill(false)),put=(i,j,b)=>{A[i][j]=!!b;A[j][i]=!b};for(let i=0;i<m;i++){put(i,i+m,bit());const q=bit();put(i,c,q);put(i+m,c,!q);for(let j=i+1;j<m;j++){const o=bit()?i:j,r=o===i?j:i,v=bit();for(let x=0;x<2;x++)for(let y=0;y<2;y++)put(o+x*m,r+y*m,x===v);}}
const dp=(starts,arc)=>{let d=new Uint32Array(Q*n);for(const i of starts)d[(1<<i)*n+i]=1;for(let s=1;s<Q;s++)for(let i=0;i<n;i++)if(d[s*n+i])for(let j=0;j<n;j++)if(!(s>>j&1)&&arc(i,j))d[(s|1<<j)*n+j]+=d[s*n+i];return d;},h=arc=>dp(Array.from({length:n},(_,i)=>i),arc).slice((Q-1)*n).reduce((a,b)=>a+b,0);
const old=h((i,j)=>A[i][j]);for(let x=0;x<m;x++){let y=x+m;if(!A[x][y])[x,y]=[y,x];const seam=(i,j)=>i===x&&j===y||i===y&&j===x,cut=(i,j)=>A[i][j]&&!seam(i,j);const e=(a,b)=>{const d=dp([a],cut);let z=0;for(let s=1;s<Q;s++){let k=0;for(let u=s;u;u&=u-1)k++;if(k&1)z+=d[s*n+b];}return z;};let diff=h((i,j)=>A[i][j]!==seam(i,j))-old;if((diff-2*(e(x,y)-e(y,x)))%8)throw Error("mismatch");seen[(diff%8+8)%8]=true;checks++;if(x>=m)x-=m;}}
return {checks,seen};})());
```
