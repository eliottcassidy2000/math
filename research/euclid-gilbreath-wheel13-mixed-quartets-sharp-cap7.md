# The mixed quartet pair repairs the fixed wheel-13 frame at cap seven

The [local stronger-wheel classification](https://github.com/eliottcassidy2000/math/blob/67580579a72dee9b5f16453986673c88462fa98c/research/euclid-gilbreath-four-way-cores-wheel-prime-sensitivity.md) leaves 277–295 (suffix 34) and 340–361 (suffix 424) in the actual integer frame from 527 to 1777. Unlike the [two-span-18 repair](https://github.com/eliottcassidy2000/math/blob/97a5acc8c534f2fff2989735746dc76dc65c1d69/research/nemenyi-gilbreath-wheel13-four-way-seam-relocation.md), this **mixed** 18+21 pair needs no phase change or relocation and glues at the sharp cap **seven**. The endpoint frame and modulus are kept fixed.

The half-span gap between allowed offsets 168 and 175 forces cap≥7 even without marked motifs. At cap7 the unique four-gap history producing the first motif's state is 5424. The second has four eligible histories, 5643, 3343, 4243, 1243, starting at offsets 322,327,327,330. All four can be connected to the first motif and the final endpoint. The full set of tape lengths in this construction is every integer from **116 to 234**.

The following 116-gap template attains the minimum:
```
7567666366575765766567666366575754575757654636 5424 [core] 34 65754 5643 [core] 424 5757576576636665766654657656676665766636657654
```
Each core is independently one of 335,353,515,533. Literal replay of all sixteen gives one identical fourth-row word and terminal difference state (4,1,0,0), at the physical endpoint 1777. The sixteen tapes are wheel-legal, not asserted to be consecutive primes.

## Exhaustive length and literal checks

```js
const ok=s=>[3,5,7,11,13].every(q=>(527+2*s)%q);
function add(x,e){let a=[x];for(let y of e){x=Math.abs(x-y);a.push(x);}return a;}
function histories(end,targets){let out=[];for(let a=1;a<=7;a++)for(let b=1;b<=7;b++)for(let c=1;c<=7;c++)for(let d=1;d<=7;d++){
 let g=[a,b,c,d],j=end-a-b-c-d,start=j,E=[];
 if(!ok(j))continue;for(let x of g){j+=x;if(!ok(j))break;E=add(x,E);}
 if(targets.includes(E.join()))out.push([start,g.join("")]);
}return out.sort((a,b)=>a[0]-b[0]||a[1].localeCompare(b[1]));}
function lengths(a,b){let z=Array(b+1).fill(0n);z[a]=1n;for(let j=a+1;j<=b;j++)if(ok(j))for(let k=1;k<=7&&j-k>=a;k++)z[j]|=z[j-k]<<1n;return z[b];}
function convolution(a,b){let z=0n;for(let i=0;a;a>>=1n,i++)if(a&1n)z|=b<<BigInt(i);return z;}
const f=histories(277,["4,2,0,1"]),g=histories(340,["3,1,0,1","3,1,1,1","3,1,1,0"]);
if(JSON.stringify(f)!=='[[262,"5424"]]'||JSON.stringify(g)!=='[[322,"5643"],[327,"3343"],[327,"4243"],[330,"1243"]]')throw Error("history");
let z=0n;
for(let [i] of f)for(let[j]of g)z|=convolution(convolution(lengths(0,i),lengths(295,j)),lengths(361,625))<<19n;
if(z!==(((1n<<119n)-1n)<<116n)||!ok(168)||!ok(175)||Array.from({length:6},(_,i)=>169+i).some(ok))throw Error("frontier");
let obs=new Set();
for(let a of ["335","353","515","533"])for(let b of ["335","353","515","533"]){
 let w="7567666366575765766567666366575754575757654636"+"5424"+a+"34"+"65754"+"5643"+b+"424"+"5757576576636665766654657656676665766636657654";
 let p=0,E=[],word="";for(let x of Array.from(w,Number)){p+=x;if(!ok(p)||x>7)throw Error("gap");E=add(x,E);if(E.length===5)word+=E.pop();}
 if(p!==625||w.length!==116||E.join()!=="4,1,0,0")throw Error("endpoint");obs.add(word);
}if(obs.size!==1)throw Error("observation");
```

A bridge needs only allowed offsets and the gap cap because the chosen four-gap histories overwrite its incoming depth-four state before each core. In the reverse direction, any realization of these same marked windows has one of the enumerated histories and splits into the three bridge intervals, so the length test loses no realization in this model.
