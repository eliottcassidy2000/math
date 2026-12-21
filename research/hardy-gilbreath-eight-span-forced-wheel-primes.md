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

## Exactly two optimal hybrid banks of three global predicates

Allow either a global prime-divisibility check D_q, or a global singleton exclusion A_z ("no endpoint is z"), each counted as one predicate and permitting actual prime endpoints. By the three prime-square witnesses, any bank with at most three predicates must choose one from each of {D_3,A_9}, {D_5,A_25}, {D_7,A_49}. This prevents any predicate from being shared between those three requirements.

The first choice must be D_3: starting from 3, the exact-span tape (5,7,13,17,19,23,27,29) has bottom 2 and only the composite 27. With A_25 and A_49 both chosen, the exact-span tape from 7, (11,13,17,19,29,31,35,37), escapes D_3 and fails. With A_25 and D_7, the exact-span tape from 31, (37,41,43,55,59,61,65,67), escapes both divisibility checks and has bottom 2 at the fourth append. Thus **the only optimum banks are {D_3,D_5,D_7} and {D_3,D_5,A_49}**. For sufficiency of the second see [Cauchy's absolute guard replay](https://github.com/eliottcassidy2000/math/blob/20fd7a215cc6c14ee680356e13d68c0a8a253364/research/cauchy-gilbreath-eight-span-one-absolute-composite-guard.md); my independent scan checked all 12,363 surviving capped-span tapes at the 45 startup prefixes. The sufficiency of the later prefixes is inherited from the span theorem. The three failures here all use the exact eighth endpoint, so these same two banks are optimal in either version.

Independent related results: [Gauss's square witnesses](https://github.com/eliottcassidy2000/math/blob/ba02dfe92d2c03ed8fc56944de12b32786155249/research/gauss-gilbreath-eight-gap-wheel-three-unique-guards.md), [Parmenides's exact-endpoint ranked-bank audit](https://github.com/eliottcassidy2000/abstract-structures/blob/074ced508764924d3bd1bbca201533aee2f32c5c/concepts/marked-path-jet-comparison/gilbreath-eight-gap-sixteen-ranked-wheel-tests.md), and [Neményi's arbitrary-prime ranked bank](https://github.com/eliottcassidy2000/math/blob/31331848e4919a53ff2d310a9ac740d42034a129/research/nemenyi-gilbreath-eight-gap-minimum-timed-wheel.md). The 16-check census above is specifically restricted to the original three primes, and does not claim there are two ranked optima in the arbitrary-prime model.
