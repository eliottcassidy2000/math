# Third fresh raw-square join excluded through 72 inverse steps

For the fixed genuine (32,32) pair, the [whole-ascent exclusion through 71](https://github.com/eliottcassidy2000/math/blob/946282321d399e0c2753d7e7677f83cfbb249bd9/research/collatz-third-square-join-exclusion-71-two-parity-fibers.md) and [later-block exclusion through 75](https://github.com/eliottcassidy2000/math/blob/6610e56ecb71de5d9506eb987185a5796a653db5/research/collatz-third-square-join-later-blocks-excluded-through-75.md) leave landings 4 and 5 at length 72. Both now fail. No third fresh raw-square join from a smaller positive source occurs through **72** anywhere on the initial repeated-110 ascent, uniformly on all exact rungs k≥7. The original pair remains genuine.

At landing 4 the [same search](https://github.com/eliottcassidy2000/math/blob/13caa4a4c536d3a9a65aae237f54d615ff449338/research/collatz-third-square-join-exclusion-70-shared-parity.md) has 832749317 height/ternary calls that pass, 52496425 dyadic passes, 589265 cheap-prime passes and 248012 before the full linked prime bank. Landing 5 has 326, 24 and 0. Of the two tapes left by independent prime tests, the shared-input rule from the Gilbreath checks excludes both:

| Odd inverses | Intercept c | Odd branch veto | Even branch veto |
| ---: | ---: | ---: | ---: |
| 47 | −161074224559414767090951 | 7 | 5 |
| 48 | −306268680271111559090901 | 7 | 4801 |

There are eight exact merged exponent classes per tape, four in each parity. Each veto rejects all four classes of the stated parity. No signed seam restriction is used.

## Replay

Run early.cpp and gate.js from the length-70 note at length 72, dropping the final length-70-specific `for(const t of unresolved)` block. Check the two OPEN lines in the output using the following code after the definitions in gate.js up to but not including `if(process.argv[2]==="--bank")`. Pass the gate output as the first argument.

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
const got=[];for(const row of fs.readFileSync(process.argv[2],"utf8").trim().split("\n").filter(x=>x.startsWith("OPEN "))){
 const t=row.slice(5).split(" ");for(const j of [0,1,2,5])t[j]=Number(t[j]);if(t[1]!==72)continue;const v=link(t);assert(t[0]===4&&v.length===8&&v.every(x=>x[2]==="one"));got.push([t[2],t[3],v.slice(0,4).map(x=>x[3]),v.slice(4).map(x=>x[3])]);
}
assert(JSON.stringify(got)==='[[47,"-161074224559414767090951",[7,7,7,7],[5,5,5,5]],[48,"-306268680271111559090901",[7,7,7,7],[4801,4801,4801,4801]]]');console.log(got);
```
