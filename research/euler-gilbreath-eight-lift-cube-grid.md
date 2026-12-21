# A 2×2×2 root cube reduces the 72-prime template span to 3,778

Use the same eight drift-five charts as [Gauss's 4×2 grid](https://github.com/eliottcassidy2000/math/blob/1bee299d36b5428626061aefa6c120cebb5641e7/research/gauss-gilbreath-eight-lift-four-by-two-root-grid.md), with mandatory offsets C={0,22,30,52,60,82} and optional offsets 10+30i+2 bit_i(ID), i=0,1,2. Make the root set all eight subset sums of three positive increasing steps. Exact minimum span in this class: **3,778**, attained only by steps **420,798,2478**. The root offsets are 0,420,798,1218,2478,2898,3276,3696. There are eight valid assignments of the eight IDs; one is `21345670` in root order. This improves 10,918 in the 4×2 class.

## Finite proof

Reflect and permute axes to take steps A<B<C positive. As for Gauss, every step is divisible by six (the mandatory set fills two classes mod 3, and odd origins differ by even offsets). Pairwise disjoint intervals are equivalent to distinct sorted subset sums having gaps at least 84, which in turn means A, B−A, C−B, |C−A−B| are at least 84: these are the only potentially smallest positive differences of subset sums. Thus enumerate T=(A+B+C)/6 through 616, with a=A/6, b=B/6, c=T−a−b and each of a,b−a,c−b,|c−a−b| at least 14. Screen just the mandatory offsets modulo primes 5 through 47, sufficient because there are 48 mandatory forms. The nine survivors (root span followed by the three steps) are:

- 2268, 420, 798, 1050
- 2520, 630, 798, 1092
- 2856, 168, 378, 2310
- 2940, 420, 798, 1722
- 3066, 420, 1218, 1428
- 3486, 420, 1050, 2016
- 3486, 420, 1386, 1680
- 3528, 420, 630, 2478
- 3696, 420, 798, 2478

For each survivor, try all bijections of IDs to the eight roots. Maintain each wheel's occupied residues, and prune a partial assignment as soon as it exhausts any prime through 71. Only the last cube survives, with eight assignments. The following direct replay avoids any external dependencies.

```js
const P=[2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71],
 C=[0,22,30,52,60,82], F=P.map(p=>(1n<<BigInt(p))-1n);
const roots=(a,b,c)=>Array.from({length:8},(_,i)=>((i&1)?a:0)+((i&2)?b:0)+((i&4)?c:0)).sort((a,b)=>a-b);
const mark=(z,d,p)=>z|1n<<BigInt(d%p);
const initial=X=>P.map(p=>X.reduce((z,r)=>C.reduce((w,d)=>mark(w,r+d,p),z),0n));
const local=P.slice(2,15).map(p=>{
 const memo=new Map();
 return (a,b,c)=>{
  const k=((a%p)*p+b%p)*p+c%p;
  if(!memo.has(k)){
   const z=roots(a%p,b%p,c%p).reduce((z,r)=>C.reduce((w,d)=>mark(w,r+d,p),z),0n);
   memo.set(k,z!==(1n<<BigInt(p))-1n);
  }
  return memo.get(k);
 };
});
const ans=[];let screened=0;
for(let T=42;T<=616;T++)for(let a=14;3*a<=T;a++)for(let b=a+14;a+2*b+14<=T;b++){
 const c=T-a-b;if(Math.abs(c-a-b)<14||!local.every(f=>f(6*a,6*b,6*c)))continue;
 screened++;
 const X=roots(6*a,6*b,6*c);
 let n=0;
 function go(i,K,M){
  if(M.some((v,j)=>v===F[j]))return;
  if(i===8){n++;return;}
  for(let k=0;k<8;k++)if(!(K>>k&1)){
   const N=M.map((z,j)=>[0,1,2].reduce((w,h)=>mark(w,X[i]+10+30*h+2*(k>>h&1),P[j]),z));
   go(i+1,K|1<<k,N);
  }
 }
 go(0,0,initial(X));if(n)ans.push([6*T,6*a,6*b,6*c,n]);
}
if(screened!==9||JSON.stringify(ans)!=="[[3696,420,798,2478,8]]")throw Error([screened,ans]);
```

For assignment 21345670, the wheel leaves 32,133,024,000 possible root phases modulo 557,940,830,126,698,960,967,415,390. One explicit root phase is 124,396,779,765,680,994,030,433,171, using the least safe residue at each prime. There are 1,818 omitted even positions between the first and last designated prime, versus 5,388 in the 4×2 chart: 3778/2+1−72=1818. Unique large CRT guards suffice to kill those holes; simultaneous primality remains conditional on Dickson. The minimum is only over affine cubes with disjoint chart intervals, not arbitrary placements.
