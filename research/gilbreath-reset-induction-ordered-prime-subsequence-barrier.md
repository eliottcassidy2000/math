# The reset interval and a prime wheel do not close the induction without consecutiveness

The [deepest failed suffix test](gilbreath-terminal-reset-exact-deepest-deficit-and-height-three-hole.md) identifies the top unit-height interval and the height-three hole immediately below it. Its scan on the actual prime-2 wall does not show the sufficient conditions propagate. The following witness isolates the exact missing use of consecutiveness.

Take the increasing list of **genuine primes** (2,3,5,7,11,19,29,31), but omit 13,17,23. For each prefix through 19 the right edge has unit wall and complete reset interval. Each next listed prime, including 29 and 31, is within the crude ceiling 1+sum of the preceding right edge. The new edge at 29 is (29,10,2,2,0,0,1). Its deepest failed suffix is 10>6. The top unit-height band is 33,…,45, and the next listed prime 31 is exactly its height-three hole. The full next-prime ceiling did not predict failure: 31≤45. No finite wheel or even a full individual primality oracle can distinguish this synthetic-list obstruction from the geometric side; a proof must use an absence-of-omitted-primes condition or an equivalent coupling.

## Minimality in the stated model

Start from (2,3). Require every extension to be a genuine prime not exceeding 1+sum of the current edge. Keep all suffix tests complete until the first failure, then ask whether the exact preceding odd endpoint of the top reset band is a larger prime. The earliest failure with a prime hole occurs at the edge with last prime 29, with hole 31. The exhaustive tree is finite to that level: the complete-prefix counts at depths 2,…,6 are 1,1,1,3,6, and there is exactly one broken prefix with prime hole at depth six. The depth convention counts appends after the initial 2.

This is not a consecutive-prime counterexample. It rules out replacing the authentic successor by an arbitrary increasing prime that meets the same total cap. In particular the finitary tree can be improved by recording which skipped positions already contain known primes; merely making the wheel larger cannot help.

```js
function prime(p){if(p<2)return false;for(let j=2;j*j<=p;j++)if(p%j===0)return false;return true;}
let Q=[[[2,3],[3,1]]], stats=[], holes=[];
for(let d=2;d<=6;d++){
 let next=[];
 for(const [t,r] of Q)for(let q=t.at(-1)+2;q<=r.reduce((s,x)=>s+x,1);q+=2){
  if(!prime(q))continue;
  const e=[q];for(const x of r)e.push(Math.abs(e.at(-1)-x));
  if(e.at(-1)!==1)throw Error("old reset");
  let u=2,j=e.length-2;
  for(;j>0;j--){if(e[j]>u)break;u+=e[j];}
  if(j===0)next.push([t.concat(q),e]);
  else {
   const h=e.reduce((s,x)=>s+x,-1)-2*u;
   if(h>q&&prime(h)){
    if(e.reduce((p,x)=>Math.abs(p-x),h)!==3)throw Error("hole");
    holes.push([d,...t,q,h]);
   }
  }
 }
 Q=next;stats.push(Q.length);
}
if(String(stats)!=="1,1,1,3,6"||String(holes)!=="6,2,3,5,7,11,19,29,31")throw Error([stats,holes]);
```
