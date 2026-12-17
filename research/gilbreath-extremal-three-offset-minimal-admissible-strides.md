# Minimal admissible strides for the extremal three-offset prime strips

In the three-offset model e_j∈{0,2,4}, focus on positive strides coprime to 105 and odd prime marks. The [3/5/7 wheel](https://github.com/eliottcassidy2000/math/blob/7fe3915e0f88e82a7eebea1304d5f618c9705f4c/research/gilbreath-three-offset-wheel-sharp-variation-budgets.md) caps unrestricted strips at 84, and strips without full-width jumps at 35. The smallest strides admitting fully prime-admissible extremizers are respectively **287144** and **2288**. In particular the smallest local stride class representative for 84, S=74, is destroyed by adding prime 11 to the sieve.

The proof never assumes consistent independent choices of offsets for each prime. It intersects all the allowed offset lists first and then chooses one tape. The joint search works because for fixed S, the intercepted residue a mod p can be selected independently at each prime and combined by CRT. Only primes p≤L matter for a template of length L. Its stride must be even; two consecutive odd marks with all offsets even already force this.

For L=84 the wheel has just two starts: (S,a)=(31,24),(74,77) mod105. The second mask word is the reflection e↦4−e of the first. At p≤84 precompute the slopes d for which some intercept a leaves every canonical mask nonempty. For S≡74 use −d rather than d in that table. For example at 11 the canonical slopes allowed are 0,4,5,9; at 13 they are 0,8,11. Seven even strides below 287144 survive all these separate tests: 10426,90794,134116,189074,215176,221624,275026. Each fails the joint test. For L=35 use the joint nearest-neighbor test directly. This concerns full admissibility, not an observed 84- or 35-prime run; [the stride-eight note](https://github.com/eliottcassidy2000/math/blob/66fe96d4513c228d9ca1844d03dc783ec211c0f6/research/gilbreath-stride-eight-three-offset-admissible-prime-runs.md) explains how the prime-tuples conjecture plus an extra CRT makes any of these templates into infinitely many consecutive-prime runs.

### Witnesses and replay

At S=287144 the offset word is 2,0,4,0,0,2,2,4,2,0,4,2,2,0,4,0,0,4,0,4,2,2,4,2,0,0,2,2,4,4,0,0,2,0,0,4,0,4,4,0,4,2,2,0,4,0,0,2,2,4,2,0,4,2,0,0,2,2,0,4,0,0,2,2,0,2,0,4,4,0,4,2,2,0,4,0,0,2,0,4,4,2,4,2.
At S=2288, with adjacent-only moves, it is 0,0,2,2,0,2,0,0,2,0,0,2,2,4,4,2,0,2,2,4,2,0,0,2,0,0,2,2,4,4,2,4,2,2,0.

```js
const E=[0,2,4],g=(a,b)=>b?g(b,a%b):a;
const prime=p=>p>1&&Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(q=>p%q);
const list=L=>Array.from({length:L+1},(_,i)=>i).filter(p=>p>7&&prime(p));
function masks(S,a,L){
 return Array.from({length:L},(_,j)=>E.reduce((w,e,k)=>w|(g(a+S*j+e,105)===1?1<<k:0),0));
}
function viable(M,adj){
 let reach=7;
 for(let m of M){reach=m&(adj?(reach|reach<<1|reach>>1):7);if(!reach)return false;}
 return true;
}
function carve(M,S,p,a){
 return M.map((m,j)=>E.reduce((w,e,k)=>(a+S*j+e)%p===0?w&~(1<<k):w,m));
}
function search(S,L,adj,P,aa){
 function rec(M,i){
  if(!viable(M,adj))return false;
  if(i===P.length)return true;
  const p=P[i], seen=new Set();
  for(let a=0;a<p;a++){
   const K=carve(M,S,p,a), key=K.join();
   if(!seen.has(key)){seen.add(key);if(rec(K,i+1))return true;}
  }
  return false;
 }
 return aa.some(a=>rec(masks(S,a,L),0));
}
const all=Array.from({length:105},(_,i)=>i),starts=[];
for(const s of all)if(g(s,105)===1)for(const a of all)
 if(viable(masks(s,a,84),false))starts.push([s,a]);
if(JSON.stringify(starts)!=="[[31,24],[74,77]]")throw Error("starts");
const M=masks(31,24,84),P=list(84);
const admiss=P.map(p=>Array.from({length:p},(_,d)=>
  Array.from({length:p},(_,a)=>a).some(a=>viable(carve(M,d,p,a),false))));
let survivors=[], least=0;
for(let S=6;S<=287144;S+=2){
 const c=S%105;
 if((c!==31&&c!==74)||P.some((p,i)=>!admiss[i][((c===31?S:-S)%p+p)%p]))continue;
 survivors.push(S);if(search(S,84,false,P,[c===31?24:77])){least=S;break;}
}
if(least!==287144||survivors.join()!=="10426,90794,134116,189074,215176,221624,275026,287144")
 throw Error([least,survivors]);
let leastAdjacent=0;
for(let S=6;S<=2288;S+=2)if(g(S,105)===1&&search(S,35,true,list(35),all)){leastAdjacent=S;break;}
if(leastAdjacent!==2288)throw Error(leastAdjacent);
for(const [S,V] of [[287144,[2,0,4,0,0,2,2,4,2,0,4,2,2,0,4,0,0,4,0,4,2,2,4,2,0,0,2,2,4,4,0,0,2,0,0,4,0,4,4,0,4,2,2,0,4,0,0,2,2,4,2,0,4,2,0,0,2,2,0,4,0,0,2,2,0,2,0,4,4,0,4,2,2,0,4,0,0,2,0,4,4,2,4,2]], [2288,[0,0,2,2,0,2,0,0,2,0,0,2,2,4,4,2,0,2,2,4,2,0,0,2,0,0,2,2,4,4,2,4,2,2,0]]]){
 for(let p=2;p<=V.length;p++)if(prime(p)&&new Set(V.map((e,j)=>(S*j+e)%p)).size===p)throw Error([S,p]);
 if(S===2288&&V.some((e,i)=>i&&Math.abs(e-V[i-1])>2))throw Error("jump");
}
```
