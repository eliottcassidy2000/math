# Every five-site seam at the same actual-prime phase

The [all-seams wheel theorem](https://github.com/eliottcassidy2000/math/blob/012404fc072e139006b5a4194d18f3d525fed9ee/research/gauss-gilbreath-all-seams-common-phase-exact-wheel.md) gives slope 9 as the least admissible slope for the positive-orientation five-site family. This minimum is attained by **genuine consecutive primes** for all four marked seams at a single starting residue, **1853 mod 30030**, the wheel through 13.

| Equal bond (zero-based) | First prime | Offsets | Third row in half-gap units |
|---:|---:|---|---|
| 0 | 1275345923 | 0,18,38,54,74 | 10 |
| 1 | 151232933 | 0,20,38,54,74 | 01 |
| 2 | 124776503 | 0,20,36,54,74 | 10 |
| 3 | 648379583 | 0,20,36,56,74 | 01 |

The common phase refers to **the first prime** only. It does not mean the selected prime residues at all positions agree or that the four windows start at the same integer. The distinction between same output and same marked seam is material: even at five sites the four marked tapes realize just two different outputs.

Taking the union before screening yields 15 phases mod 30030 at slope 9. At smaller positive slopes (starting at 2), joint admissibility can already be excluded by primes through 7: mod 3 forces a multiple of 3, and both 3 and 6 fill the wheel modulo 5. The phase 1853 passes the union test, so the arithmetic frontier is witnessed at its smallest possible slope, for starts above 7.

```js
const V=[
 [1275345923,[0,18,38,54,74],"10"],
 [ 151232933,[0,20,38,54,74],"01"],
 [ 124776503,[0,20,36,54,74],"10"],
 [ 648379583,[0,20,36,56,74],"01"]
];
function prime(n){if(n<2)return false;for(let j=2;j*j<=n;j++)if(n%j===0)return false;return true;}
const phases=(s,ps)=>{
 const u=[...Array.from({length:4},(_,i)=>2*s*i), ...Array.from({length:4},(_,i)=>2*(1+s*(i+1)))];
 return Array.from({length:ps.reduce((a,b)=>a*b,1)},(_,i)=>i)
 .filter(r=>u.every(x=>ps.every(p=>(r+x)%p!==0)));
};
for(const [root,expected,target] of V){
 if(root%30030!==1853)throw Error("phase");
 let a=Array.from({length:75},(_,i)=>i).filter(i=>prime(root+i));
 if(a.join()!==expected.join())throw Error("adjacency");
 a=a.map(x=>x/2);
 for(let d=0;d<3;d++)a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));
 if(a.join("")!==target)throw Error("literal row");
}
for(let s=2;s<9;s++)if(phases(s,[2,3,5,7]).length)throw Error("minimum");
const w=phases(9,[2,3,5,7,11,13]);
if(w.length!==15||w[0]!==1853)throw Error("joint wheel");
```

The complete witness bank at five sites does not prove actual whole-family realization at seven or more sites, and makes no claim on the wall beginning at 2.

## Shared phase through prime 19

The same slope also works with the stricter shared phase **4686533 mod 9699690**, covering all primes through 19. The new starts in seam order are
`1275345923, 24787394483, 16513558913, 38919842813`.
The first is unchanged; the other three are independent consecutive-prime witnesses. This gives existence at a stricter wheel, not a claim that 19 is the largest possible shared prime.

```js
const roots=[1275345923,24787394483,16513558913,38919842813];
const offsets=[[0,18,38,54,74],[0,20,38,54,74],[0,20,36,54,74],[0,20,36,56,74]];
function prime(n){if(n<2)return false;for(let j=2;j*j<=n;j++)if(n%j===0)return false;return true;}
roots.forEach((P,h)=>{
 if(P%9699690!==4686533)throw Error("phase");
 const got=Array.from({length:75},(_,j)=>j).filter(j=>prime(P+j));
 if(got.join()!==offsets[h].join())throw Error("adjacency");
 let row=got.map(x=>x/2);
 for(let d=0;d<3;d++)row=row.slice(1).map((x,j)=>Math.abs(x-row[j]));
 if(row.join("")!==["10","01","10","01"][h])throw Error("literal output");
});
```
