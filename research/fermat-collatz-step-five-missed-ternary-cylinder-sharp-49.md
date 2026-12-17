# The step-five missed ternary cylinder first admits a smaller fresh source at reverse length 49

In the depth-64 no-111 nondescending corridor, let x=507+512u and retain the square chord x+T^5(x). For the [previously missed phase u=1 mod 3^14](https://github.com/eliottcassidy2000/math/blob/6051a7ddeb5968a9e128d6591af701ff89bb6722/research/collatz-depth64-step-five-sharp-29-square-rival-every-class.md#dropping-the-rivals-square-does-not-remove-the-ternary-address), no smaller fresh source enters that same landing through **48** inverse steps, for any lift. At **49** there is exactly one word, with 32 odd inverses and 17 even inverses:
`0000001001011001010001011110111111111111111111111`.
It works throughout the subphase u=22181095265005 mod 3^28. The source is ordinary, not square: it is frozen at 7 mod 8. Every prescribed depth-64 dyadic cylinder contains infinitely many lifts in this ternary subphase with the chord square. Through **52** the first-hit search covers only 24 out of 3^16 further ternary residues of the original phase. This is about one landing and one starting phase, not global Collatz descent.

## An exhaustive lower bound without enumerating every word to depth 48

Represent any current reverse source as y+a t and the actual seed as X+S t. Its least eligible t enforces x≥27584393904123. An even inverse maps z to 2z. If the affine expression is not constant modulo 3, its odd inverse chooses the unique digit of t mod 3 making 2z−1 divisible by 3, then restricts the *same* progression for both the seed and the reverse source. If it is constant, the inverse either works on every lift or on none. At t=0 depth, the first inverse is forced even by freshness against the original odd edge.

Both inverse maps on positive integers dominate the relaxed map O(z)=(2z−1)/3, even where O is not integral. Iterating it j times gives (z+1)(2/3)^j−1. On any existing positive legal path, for all lengths ≤j this is a lower bound. The comparison with x is affine in the shared lift t. If it fails to be smaller at the least eligible lift and its slope is at least S, a whole subtree can be discarded. This visits just 1,803 nodes for the 48-step exclusion and 2,749 for the unique 49-step result. At terminal words the test allows strict contraction or a smaller source at the least lift, so a height exception cannot be lost. Every accepted row through 52 has strict downslope and is already smaller at the least eligible lift; stopping there preserves coverage for that branch.

The unique 49-step receipt has
```
u = 22181095265005 + 22876792454961 t
z = 8733284840243199 + 9007199254740992 t.
```
To preserve the chord Q²=1793+1808u, first prescribe the needed root modulo 3^28: the right side is a square unit because u≡1 mod 3. The modulus 113 gives roots ±18. The prescribed dyadic seed class fixes the chord modulo 2^59, where 1 mod 8 ensures a root. Combining these root choices by CRT and choosing arbitrarily large positive roots gives actual lifts in the same prescribed seed class, not merely local candidates. The fresh entry checks need no Pell argument because the rival is not marked square.

For example, on the least depth-64 dyadic class, Q=428965956713356523790715373110489 and x=52109534023081136397117014636530600535133750658478960908177506299. Its step-five landing is 131902257995924126505202443298718082604557306354274869798824312822. The smaller source 40072078243778057600520006278622258963304560780466017673666363391 reaches it in 49 shortcuts by the recorded word; the incoming predecessors differ.

## Replay
```js

function scan(R,K=14){
 const P=[1n],Q=[1n];for(let i=0;i<R;i++){P.push(P.at(-1)*3n);Q.push(Q.at(-1)*2n);}
 const mod=(x,p)=>(x%p+p)%p;
 const base=507n,D=512n, min=27584393904123n;
 const M0=3n**BigInt(K),C=1793n,B=1808n;
 const stats=Array(R+1).fill(0),found=[];
 function go(y,a,r,M,w,o,e){
  let j=w.length; stats[j]++;
  const X=base+D*r,S=D*M,h=X>=min?0n:(min-X+S-1n)/S;
  const xx=X+S*h, yy=y+a*h;
  if(j&&(a<S||yy<xx)){
   found.push({j,r,M,y,a,w,o,e});
   return;
  }
  if(j===R)return;
  const l=R-j;
  if(a*Q[l]>=S*P[l]&&(yy+1n)*Q[l]>=(xx+1n)*P[l])return;
  go(2n*y,2n*a,r,M,w+"0",o,e+1);
  if(!j)return;
  if(a%3n===0n){
   if(y%3n===2n)go((2n*y-1n)/3n,2n*a/3n,r,M,w+"1",o+1,e);
  }else{
   let i=0n;while(mod(y+a*i,3n)!==2n)i++;
   go((2n*(y+a*i)-1n)/3n,2n*a,r+M*i,3n*M,w+"1",o+1,e);
  }
 }
 go(2582n,1296n*M0,1n,M0,"",0,0);
 const best=found.reduce((v,x)=>Math.min(v,x.j),Infinity);
 return {R,K,total:stats.reduce((x,y)=>x+y),stats,best,found,all:found.length};
}
const a=scan(48), b=scan(49), d=scan(52);
if(a.total!==1803 || a.all || b.total!==2749 || b.all!==1 || b.best!==49 ||
 b.found[0].r!==22181095265005n || b.found[0].M!==3n**28n || b.found[0].y%8n!==7n ||
 d.total!==4476||d.all!==17 || d.found.filter(x=>x.j===52).length!==16)throw Error("first hit");
const dis=[];
for (const x of d.found.sort((a,b)=>a.M<b.M?-1:a.M>b.M?1:0)) {
 const X=507n+512n*x.r,S=512n*x.M,L=27584393904123n;
 const t=X>=L?0n:(L-X+S-1n)/S;
 if(x.a>=S||x.y+x.a*t>=X+S*t)throw Error("lift");
 if(!dis.some(a=>x.r%a.M===a.r))dis.push(x);
}
if(dis.length!==16 || dis.reduce((s,x)=>s+3n**30n/x.M,0n)!==24n)throw Error("union");
```
