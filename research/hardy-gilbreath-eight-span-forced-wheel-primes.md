# Every prime-wheel repair of the eight-gap span model needs 3, 5, and 7

[Kaczynski's finite span theorem](https://github.com/eliottcassidy2000/math/blob/3cab4f2bbae1d2435e204d6427bec0353951cd27/research/gilbreath-eight-gap-single-span-simplex-three-prime-wheel.md) verifies that the wheel {3,5,7} suffices from prime 3 through the million-prefix panel, and that its own two-prime subwheels fail. The necessity strengthens to **arbitrary prime wheels**: each successful wheel must contain each of 3, 5 and 7. Larger primes cannot replace any of them. This strengthened necessity still holds if the endpoint span is required to be exact, not merely an upper bound.

The rule for a wheel prime q is the stated one: a hypothetical endpoint x is allowed if x=q or q does not divide x. Use these hypothetical eight-endpoint vectors, keeping the old true prime prefix:
```
missing q   old end   eight hypothetical endpoints          normalized bottoms
3           3         5 7 9 11 13 19 23 29                 1 0 0 0 0 2 1 1
5           3         5 7 13 17 19 23 25 29                1 0 2 1 0 1 0 1
7           19        29 31 37 41 43 47 49 53              2 2 0 1 1 1 1 1
```
End 29 is the actual eighth successor from 3; end 53 is the actual eighth successor from 19 (23,29,31,37,41,43,47,53). So the corresponding half-spans are exactly 13 and 17. In each row the hypothetical endpoints are all primes except the single prime square q². The square is not excluded by **any** prime other than q, so a wheel omitting q accepts the vector even if it contains all other primes. Every appended normalized bottom above 1 violates the leading-one test. The first two examples even have true-prime final endpoints and only one composite marked site; testing the final endpoint for primality cannot fix them.

This is a necessity theorem for the coarsened finite model, not a claim that these are actual prime gaps or that the wheel suffices to prove Gilbreath indefinitely.

## Literal replay

```js
const rows=[[3,3,[5,7,9,11,13,19,23,29],[1,0,0,0,0,2,1,1]],[5,3,[5,7,13,17,19,23,25,29],[1,0,2,1,0,1,0,1]],[7,19,[29,31,37,41,43,47,49,53],[2,2,0,1,1,1,1,1]]];
function append(E,x){const v=[x];for(const y of E){x=Math.abs(x-y);v.push(x);}return v;}
const P=[];
for(let p=2;p<=53;p++)if(P.every(q=>p%q))P.push(p);
for(const [q,start,endpoints,expected] of rows){
 const n=P.indexOf(start),e0=P[n+8];
 if(e0!==endpoints.at(-1)||endpoints.filter(p=>!P.includes(p)).join()!==String(q*q))
  throw Error("span or marked sites");
 let E=[],r=3;
 for(let i=P.indexOf(3)+1;i<=n;i++){E=append(E,(P[i]-r)/2);r=P[i];}
 const B=[];for(const z of endpoints){E=append(E,(z-r)/2);B.push(E.at(-1));r=z;}
 if(B.join()!==expected.join()||Math.max(...B)<=1)throw Error("literal fold");
}
```

## A fixed named bank: 16 checks are necessary and sufficient

This is a **single** bank for every early prefix (0 through 44), not the [prefix-specific banks](https://github.com/eliottcassidy2000/math/blob/17b33a9e1a20a319b52a3ee0e95b1af6252be96d/research/riemann-gilbreath-eight-gap-sparse-wheel-guards.md), which can use fewer checks. A reading is one named endpoint number and one divisor from {3,5,7}. The later prefixes, 45 onward, need no checks by the pinned span theorem.

Enumerate all 10,791,826 positive eight-gap vectors under their actual early span caps. There are 9,086 distinct rejected-tape violation masks among the unsafe vectors (a violation is a composite endpoint divisible by one of the named primes under the wheel convention). Under inclusion the minimal family consists of:
- 15 singleton requirements: divisor 3 or 5 at each of the first seven endpoints; divisor 7 at endpoint 7.
- One pair requirement: divisor 7 at endpoint 1 **or** at endpoint 6.

There are therefore exactly **two** optimal fixed banks, both of size 16: take every singleton and choose one side of that pair. None needs a check at endpoint 8. This global bank uses the inequality version of the span model, unlike the exact-span witnesses above.

### Census replay
```js
const P=[];
for(let q=2;q<270;q++)if(P.every(p=>q%p))P.push(q);
P.shift();
const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n};
const qs=[3,5,7],bad=new Set;
let base=[],total=0,survive=0;
for(let n=0;n<=44;n++){
 if(n){let x=(P[n]-P[n-1])/2,u=[x];for(let y of base){x=Math.abs(x-y);u.push(x);}base=u;}
 const p=P[n],S=(P[n+8]-p)/2;
 const mark=Array.from({length:S+1},(_,i)=>qs.reduce((m,q,j)=>{
   const z=p+2*i;return m|((z!==q&&z%q===0)?1<<j:0);
 },0));
 const edge=Array.from({length:9},(_,i)=>new Int16Array(n+i));edge[0].set(base);
 function walk(k,r,mask,fail){
  if(k===8){total++;if(!mask)survive++;if(fail)bad.add(mask);return;}
  const d=edge[k],e=edge[k+1];
  for(let j=r+1;j<=S-7+k;j++){
   let x=j-r;
   if(!fail){e[0]=x;for(let i=0;i<d.length;i++){x=Math.abs(x-d[i]);e[i+1]=x;}}
   walk(k+1,j,mask|(mark[j]<<(3*k)),fail||x>1);
  }
 }
 walk(0,0,0,false);
}
const minimal=[];
for(const x of [...bad].sort((a,b)=>pc(a)-pc(b)))if(!minimal.some(y=>(x&y)===y))minimal.push(x);
const must=Array.from({length:7},(_,i)=>[1<<(3*i),1<<(3*i+1)]).flat().concat(1<<20);
const expected=must.concat((1<<2)|(1<<17)).sort((a,b)=>a-b);
if(total!==10791826||survive!==1521||bad.size!==9086||
  minimal.sort((a,b)=>a-b).join()!==expected.join())throw Error("census");
```
