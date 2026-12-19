# Nine measured difference rows and one bit suffice for the wall-free Gilbreath panel

For the first 8,192 half-gaps starting at prime 3, supply cap 36, all source residues modulo 8, and off-wall colors modulo 8 only through depth **9**. The eight predicates of the [cut-13 wheel bank](https://github.com/eliottcassidy2000/math/blob/6748db4c16741b4113446ddaf160da9c78d3d485/research/heraclitus-gilbreath-five-more-cuts-eight-tests-fifteen-rows.md) still certify the full wall if we read one more bit: the second binary digit of the depth-13, column-15 cell (zero-based), at append 29. This is the same single-coordinate repair [originally checked with twelve rows](https://github.com/eliottcassidy2000/abstract-structures/blob/922f84582a713795b392ac46e2cfabfaae7423d2/abstract-concepts/gilbreath-nine-wheel-predicates-thirteen-rows-full-binary-reset.md#addendum-one-bit-replaces-the-thirteenth-row).

This bypasses rather than contradicts the [sharp complete-row frontier](https://github.com/eliottcassidy2000/math/blob/ea2d68f24594440a468919dbf6eb7ffc05a51816/research/gilbreath-ten-color-rows-sharp-wheel-reset-frontier.md): at nine complete rows **every** test in the 39-predicate menu leaves a bad history with an exact splice back to the measured diagonal. Thus one additional bit is optimal with those nine complete rows and that wheel menu. The eight wheel tests are also optimal among individual prime predicates at cuts 1–16: [Weil’s stronger-data lower bound](https://github.com/eliottcassidy2000/math/blob/4409de78b39e65ccd85f7fd8a3189a26db78b1ff/research/weil-gilbreath-eight-tests-all-primes-through-sixteen.md) already rules out seven with all off-wall colors, including our extra bit.

The shared-diagonal scan through append 84 proves all earlier walls, with a peak of 4,699 states. Without *any* wheel predicates or the extra bit, the nine measured rows force the whole off-wall part of row 83 to be binary. Row 81 instead has exactly one surviving hot coordinate, append 1,105, where the only hot value is 2 and the true value is 0. The second binary digit there makes the earlier row 81 binary too, so there is a two-bit option for the earlier reset. Omitting row 9 while retaining just the startup bit produces seven bad-flag states at append 84; that is not a lower bound against the entire color panel. Neither version uses measured wall values, extra anchors, exact gaps, or a prime input beyond the stated finite measurements.

The recurrence, identification of omitted wall cells, and the flag are all as in the linked replay. In the optional earlier option the extra observation uses the same bit mask 2 but at depth 81. Once the whole row is binary, all later differences on the half-gap triangle are XOR. This is a finite supplied-color certificate.

```js
console.log((()=>{

function primePanel() {
 const marked=[], composite=new Uint8Array(90000);
 for(let p=2;marked.length<8194;p++) if(!composite[p]) {
   marked.push(p); for(let q=p*p;q<composite.length;q+=p) composite[q]=1;
 }
 if(marked.at(-1)!==84053) throw Error("wrong panel");
 return marked.slice(2).map((p,i)=>(p-marked[i+1])/2);
}
const N=8192, D=83, P=[3,5,7], actual=primePanel();
const subsets=(k)=>Array.from({length:512},(_,mask)=>Array.from({length:9},(_,i)=>i+1).filter(i=>mask&(1<<(i-1)))).filter(x=>x.length===k);
const step=(old,u)=>{
 const d=[u]; for(let j=0;j<Math.min(old.length,D);j++) d.push(Math.abs(d[j]-old[j]));
 return d;
};
const rejects=(p)=>P.some(q=>p!==q&&p%q===0);
function scan(K,bank,track) {
 let data=[], live=[{d:[],prime:3,bad:false}], max=1, row64=0;
 const last=bank.at(-1)??0, check=new Set(bank);
 for(let n=1;n<=K;n++){
   data=step(data,actual[n-1]); const next=new Map();
   for(const {d,prime,bad} of live) for(let u=data[0]%8||8;u<=36;u+=8) {
     const p=prime+2*u;
     if(check.has(n)&&rejects(p)) continue;
     const f=step(d,u).slice(0,depth+1);
     if(f.some((x,j)=>j!==0&&n!==j+1&&((x-data[j])%8!==0))) continue;
     const danger=track&&(bad||(n<=D+1&&f.at(-1)>1));
     if(n>D+1) row64=Math.max(row64,f[D]);
     const phase=n>=last?0:p<=7?p:7+p%105+1;
     const key=String.fromCharCode(...f)+"|"+phase+"|"+Number(danger);
     if(!next.has(key)) next.set(key,{d:f,prime:n>=last?0:p,bad:danger});
   }
   live=[...next.values()]; if(!live.length) throw Error("lost measured tape");
   max=Math.max(max,live.length);
 }
 return {bad:live.filter(s=>s.bad).length,max,row64};
}

const predicates={2:[5],3:[3],4:[3],5:[3,7],7:[3],8:[3,5,7],10:[3]};
const cell=(n,j)=>n*65+j;
function sparse(K,read,pred={},track=false,depth=64,mask=7){
 let data=[],live=[{d:[],p:3,bad:false}],peak=1,hot=[],bad=0;
 const last=Math.max(0,...Object.keys(pred).map(Number));
 for(let n=1;n<=K;n++){
 data=step(data,actual[n-1]); const next=new Map(), values=new Set();
 for(const {d,p,bad:old} of live)for(let u=data[0]%8||8;u<=36;u+=8){
 const p2=p+2*u;if(pred[n]?.some(q=>p2!==q&&p2%q===0))continue;
 const f=step(d,u);
 if(f.some((v,j)=>j&&n!==j+1&&read(n,j)&&((v^data[j])&((j===13||j===81)?mask:7))))continue;
 if(n>depth+1&&f[depth]>1)values.add(f[depth]);
 const bad=track&&(old||(n<=depth+1&&f.at(-1)>1));
 const key=String.fromCharCode(...f)+(n<last?"|"+p2:"")+(bad?"!":"");
 if(!next.has(key))next.set(key,{d:f,p:n<last?p2:0,bad});
 }
 if(values.size)hot.push([n,[...values].sort((a,b)=>a-b),data[depth]]);
 live=[...next.values()];if(!live.length)throw Error("true tape lost");
 peak=Math.max(peak,live.length);
 }
 bad=live.filter(v=>v.bad).length;
 return {peak,hot,bad};
}


const b={5:[3],7:[3],8:[5,7],10:[3],12:[3,5],13:[3]};
const shallow=(n,j)=>j<=9;
const early=(n,j)=>shallow(n,j)||(n===29&&j===13);
const faster=(n,j)=>shallow(n,j)||(n===1105&&j===81);
const wall=sparse(84,early,b,true,83,2);
const reset=sparse(N,shallow,{},false,83,2);
const before=sparse(N,shallow,{},false,81,2);
const after=sparse(N,faster,{},false,81,2);
const eight=sparse(84,(n,j)=>j<=8||(n===29&&j===13),b,true,83,2);
if(wall.bad||reset.hot.length||after.hot.length||eight.bad!==7||
 JSON.stringify(before.hot)!=="[[1105,[2],0]]")throw Error("replay failed");
return {wall,reset,before,after,eight};
})());
```

## Eight-row alternative: four bits, same wheel

Keep just depths 1–8, and read the third binary digit at the following four off-wall coordinates, written as (append, depth): **(20,9), (23,9), (17,10), (29,13)**. The same eight predicates certify the wall through depth 83. Independently, even if all four named bits are omitted, the full scan with depths 1–8 forces the row-83 off-wall reset. This is a sufficient four-bit bank; no optimality over bit addresses is claimed.

For replay, change the color-mismatch mask from `((j===13||j===81)?mask:7)` to `(read(n,j)===4?4:((j===13||j===81)?mask:7))` and append this check before the final return:
```js
const extras=new Set(["20,9","23,9","17,10","29,13"]);
const bank8=(n,j)=>j<=8?7:extras.has(n+","+j)?4:0;
if(sparse(84,bank8,b,true,83).bad||
   sparse(N,(n,j)=>j<=8,{},false,83).hot.length)throw Error("8-row bank failed");
```
