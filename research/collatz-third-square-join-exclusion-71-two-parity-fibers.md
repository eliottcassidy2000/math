# Third fresh raw-square join excluded through 71 inverse steps

For the original genuine (32,32) pair the initial repeated-110 ascent has no third fresh raw-square join from a smaller positive source through inverse length **71**. The [length-70 proof](https://github.com/eliottcassidy2000/math/blob/13caa4a4c536d3a9a65aae237f54d615ff449338/research/collatz-third-square-join-exclusion-70-shared-parity.md) and [length-75 later-block proof](https://github.com/eliottcassidy2000/math/blob/6610e56ecb71de5d9506eb987185a5796a653db5/research/collatz-third-square-join-later-blocks-excluded-through-75.md) reduce the new work to landings 4 and 5 at length 71.

The same C++ replay with length 71 counts 252081486 height/ternary, 14286053 dyadic and 160982 cheap-bank passes at landing 4. At landing 5 the counts are 301, 23 and 0. The separate full linked prime tests leave precisely two tapes at landing 4:

| Odd inverses | Intercept c | Veto on odd exponent | Veto on even exponent |
| ---: | ---: | ---: | ---: |
| 47 | −150452455534447885236999 | 97 | 7 |
| 46 | −249888576301559250877512 | 5 | 7 |

In both rows there are eight merged exponent classes, four per parity. The indicated primes exclude all four classes of the indicated parity. Taking these vetoes with one shared parity is the same input-preserving step as at length 70; no modular table seam is assumed.

## Replay addendum

Run early.cpp and gate.js from the length-70 proof at length 71. For this run, remove the final length-70-specific loop beginning `for(const t of unresolved)` in gate.js; keep the output lines beginning OPEN. Run the following block after the common definitions in gate.js up to but not including `if(process.argv[2]==="--bank")`, supplying that output file as the first argument. The assertions check both terminal tapes and their whole-class vetoes.

```js

const fs=require("fs");
function link(t){
 const [F,A,B,ph]=v_classes(t),classes=getJoint(ph);
 let out=[];
 for(const [e0,L] of classes){
  const bins=[];let no=null;for(const [p,P,d,D,V,sq] of bs){
   const a=Number(v_mod(A*F,P)),b=Number(v_mod(B*F,P));
   const g=Number(v_gcd(L,D)),r=Number(e0%BigInt(g));
   let E=[];for(let u=r;u<d;u+=g)if(sq[(a*V[u]+b)%p])E.push(u);
   if(!E.length){no=p;break;}
   if(E.length*g<d)bins.push([p,d,E]);
  }
  if(no!==null){out.push([e0.toString(),L.toString(),"one",no]);continue;}
  bins.sort((a,b)=>a[2].length-b[2].length||a[0]-b[0]);
  outer:for(let i=0;i<bins.length;i++){
   const [p,m,A]=bins[i];for(let j=i+1;j<bins.length;j++){
    const [q,n,B]=bins[j],f=gd(m,n);if(f===1)continue;
    const M=new Set(A.map(x=>x%f));if(!B.some(x=>M.has(x%f))){no=[p,q,f,[...M],[...new Set(B.map(x=>x%f))]];break outer;}
   }
  }
  if(no!==null){out.push([e0.toString(),L.toString(),"pair",no]);continue;}
  out.push([e0.toString(),L.toString(),"open",bins.slice(0,12)]);
 }return out;
}
const got=[];
for(const row of fs.readFileSync(process.argv[2],"utf8").trim().split("\n").filter(x=>x.startsWith("OPEN "))){
 const t=row.slice(5).split(" ");for(const j of [0,1,2,5])t[j]=Number(t[j]);if(t[1]!==71)continue;
 const v=link(t);assert(t[0]===4&&v.length===8&&v.every(x=>x[2]==="one"));
 got.push([t[2],t[3],v.slice(0,4).map(x=>x[3]),v.slice(4).map(x=>x[3])]);
}
assert(JSON.stringify(got)==='[[47,"-150452455534447885236999",[97,97,97,97],[7,7,7,7]],[46,"-249888576301559250877512",[5,5,5,5],[7,7,7,7]]]');
console.log(got);
```
