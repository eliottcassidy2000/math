# Strict seven-gap, three-moment collisions: gap-cap floor 35; wheel floor at least 51

Use half-gaps, so that the prime offsets are twice the cumulative offsets. Compare two length-seven words in positive integers, pinning their first and last gaps and total span. Require their cumulative offsets to agree in the first three power sums and their full absolute-difference sign tapes to be identical and zero-free.

The exact smallest possible **maximum individual half-gap** for an apex collision is **35**, attained by six unordered pairs (reflections included). One witness is
```
12 17 8 18 11 34 18  -> 3
12 19 3 23  8 35 18  -> 1
```
All 6,035,000 full border completions at cap 50 after the common strict five-gap tape filter were checked. There is **no individually wheel-admissible pair** at cap 50 (test both words at 3, 5 and 7; 2 is automatic after doubling and every larger prime has more than eight residues). Thus no such pair exists inside *any* bounded tape whose positive half-gaps are at most 16, regardless of tape length or whether cap 16 originally referred to full gaps. This excludes the specified readout collision, not a failure of Gilbreath. The previous [minimum-span search](https://github.com/eliottcassidy2000/math/commit/7a7882e7581d93cd3d2346a8269cd3af95e70183) optimizes a different norm and gives an admissible witness of half-gap cap 88.

## Why the enumeration is exhaustive

The four common pins are cumulative positions 0, 1, 6, 7. There are four free sites, separated by three internal half-gaps. Record their shape as a quadruple u starting at zero, its sum t, and its integer centered quadruple w=4u−t. Equal first three moments of the full offsets, given the pins, hold exactly when the aligned free-site sums, centered second and third moments agree. A common alignment over the integers is possible iff the shape sums agree modulo 4. This gives a cubic-size bank of internal shapes, rather than an exhaustive sweep over two seven-gap words. Equal strict sign tapes imply equal strict tapes on both contiguous subwords of lengths three and five. The inner and outer borders then enumerate all positions allowed by positivity and cap. No check assumes the two possible starts have the same wheel phase.

```js
function census(C){
 const G=new Map(), out={};let corepairs=0,tested=0;
 const fold=g=>{let b=0;while(g.length>1){const h=[];for(let i=0;i+1<g.length;i++){let d=g[i+1]-g[i];if(!d)return null;b=2*b+(d>0?1:0);h.push(Math.abs(d))}g=h}return [b,g[0]]};
 const pass=g=>{let hs=[0];for(const v of g)hs.push(hs.at(-1)+v);return [3,5,7].every(p=>new Set(hs.map(x=>x%p)).size<p)};
 for(let b=1;b<=C;b++)for(let c=1;c<=C;c++)for(let d=1;d<=C;d++){
   const f=fold([b,c,d]);if(!f)continue;
   const u=[0,b,b+c,b+c+d], t=u.reduce((a,b)=>a+b), w=u.map(x=>4*x-t);
   const key=[t%4,w.reduce((s,x)=>s+x*x,0),w.reduce((s,x)=>s+x*x*x,0),f[0]].join(",");
   if(!G.has(key))G.set(key,[]);G.get(key).push(w);
 }
 for(const arr of G.values())for(let i=0;i<arr.length;i++)for(let j=0;j<i;j++){
   const a=arr[i],b=arr[j],z=Math.min(a[0],b[0]);
   const u=a.map(x=>(x-z)/4),v=b.map(x=>(x-z)/4);
   const g=u.slice(1).map((x,k)=>x-u[k]),h=v.slice(1).map((x,k)=>x-v[k]);
   const L=Math.max(u[0],v[0]),R=Math.max(u[3],v[3]),R0=Math.min(u[3],v[3]);
   if(C-L<1||R+1>R0+C)continue;
   corepairs++;
   for(let x=1;x<=C-L;x++)for(let y=R+1;y<=R0+C;y++){
     const a=[x+u[0],...g,y-u[3]], b=[x+v[0],...h,y-v[3]], fa=fold(a), fb=fold(b);
     if(!fa||!fb||fa[0]!==fb[0])continue;
     for(let l=1;l<=C;l++)for(let r=1;r<=C;r++){
       const A=[l,...a,r], B=[l,...b,r],f=fold(A),k=fold(B);tested++;
       if(!f||!k||f[0]!==k[0]||f[1]===k[1])continue;
       const m=Math.max(...A,...B),q=out[m]??={strict:0,admiss:0,example:null,wheel:null};q.strict++;q.example??=[A,B,f[1],k[1]];
       if(pass(A)&&pass(B)){q.admiss++;q.wheel??=[A,B,f[1],k[1]];}
     }
   }
 }
 return {corepairs,tested,out};
}
const r=census(50);
if(r.tested!==6035000 || Number(Object.keys(r.out)[0])!==35 ||
  r.out[35].strict!==6 || Object.values(r.out).some(x=>x.admiss!==0))
  throw Error(JSON.stringify(r));
console.log(r);
```
