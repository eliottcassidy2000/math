# Exact single upper-bound threshold frontier through cut 84

In the [single upper-bound-bit model](https://github.com/eliottcassidy2000/math/blob/d7d9408cbfc2f941c2c34be798e714842774d9de/research/hadamard-gilbreath-one-upper-bit-no-primality.md), retain the source residues, positive cap 36, the starting mark 3, and the indicated number of full off-wall mod-8 rows. There are no other arithmetic checks. Write p_n for the true endpoint at cut n, and permit one statement of the form 'the candidate endpoint at cut n is less than T', with the measured answer true.

For **seven** rows, every cut from **5 through 84** works, and no cut 1–4 works. For **six** rows, every cut from **29 through 84** works, and no earlier cut works. In either case the exact integer thresholds at a working cut are

    p_n + 1 <= T <= p_n + 16.

In particular the one bit **'the 29th endpoint is below 128'** proves every wall height through row 83 with six off-wall rows and no extra off-wall bits. The actual endpoint at that cut is 127. The further reset test below shows that this same one bit and six rows certify all 8,191 later wall depths.

## Compute all endpoint minima in one forward/backward pass

Make one layered graph of exact right diagonals and historical wall-failure flags, with the supplied colors enforced and no arithmetic filters. A forward min-plus pass stores, at each node at layer n, the smallest cumulative gap increment 2 times the sum of the first n values among paths to that node. There is no need to keep the cumulative mark in the state: future allowed edges depend only on the diagonal, the flag, and the layer.

At layer 84 mark two final acceptance sets: every flagged state, and flagged states whose diagonal equals the measured integer diagonal. Propagate those two acceptances backward through the same edges. At each layer, minimize the stored forward cost over nodes reaching each acceptance set, then add 3. This gives the smallest bad endpoint for that cut, with and without the splice requirement. It works simultaneously for all 84 cuts.

The two minima agree at every cut in both color models. At the nonworking cuts they equal the true endpoint; at all working cuts they equal the true endpoint plus 16. A minimum with the splice requirement gives a concrete path whose true suffix can be attached without changing any later supplied difference colors. Hence failure for a nonworking cut, or for a looser threshold, still holds if the verifier is given every column of the specified color rows. This statement does not address lower-bound queries, cuts beyond 84, or the infinite conjecture. Early measured endpoints at this scale use the least positive representatives of the source residues, so a successful threshold indirectly identifies the chosen endpoint.

## Replay
```js

function primePanel() {
 const marked=[], composite=new Uint8Array(90000);
 for(let p=2;marked.length<8194;p++) if(!composite[p]) {
   marked.push(p); for(let q=p*p;q<composite.length;q+=p) composite[q]=1;
 }
 if(marked.at(-1)!==84053) throw Error("wrong panel");
 return marked.slice(2).map((p,i)=>(p-marked[i+1])/2);
}
const N=8192, D=83, P=[3,5,7], actual=primePanel();
const step=(old,u)=>{
 const d=[u]; for(let j=0;j<Math.min(old.length,D);j++) d.push(Math.abs(d[j]-old[j]));
 return d;
};



function allCuts(H){
 const L=84, hist=[], rows=[[]], actualMark=[3], key=(f,b)=>String.fromCharCode(...f)+(b?"!":"");
 for(let n=1;n<=L;n++){rows.push(step(rows[n-1],actual[n-1]));actualMark.push(actualMark[n-1]+2*actual[n-1]);}
 function hops(n,d,b,visit){
  const a=rows[n];
  for(let u=a[0]%8||8;u<=36;u+=8){
   const f=step(d,u);
   if(f.some((v,j)=>j&&j<=H&&n!==j+1&&((v-a[j])&7)))continue;
   const bad=b||f.at(-1)>1;visit(key(f,bad),f,bad,u);
  }
 }
 hist.push(new Map([["",{d:[],bad:false,cost:0}]]));
 for(let n=1;n<=L;n++){
  const next=new Map();
  for(const {d,bad,cost} of hist[n-1].values())hops(n,d,bad,(k,f,failed,u)=>{
   if(!next.has(k)||next.get(k).cost>cost+2*u)next.set(k,{d:f,bad:failed,cost:cost+2*u});
  });
  hist.push(next);
 }
 let r=new Map();const result=[];
 for(const [k,{d,bad}] of hist[L])if(bad)r.set(k,1+(d.every((v,j)=>v===rows[L][j])?2:0));
 for(let n=L;n>=1;n--){
   let any=Infinity,splice=Infinity;const before=new Map();
   for(const [k,flags] of r){const v=hist[n].get(k).cost;if(flags&1)any=Math.min(any,v);if(flags&2)splice=Math.min(splice,v);}
   result.push([n,actualMark[n],3+any,3+splice]);
   for(const [k,{d,bad}] of hist[n-1]){
     let fl=0;hops(n,d,bad,l=>{fl|=r.get(l)||0;});if(fl)before.set(k,fl);
   }
   r=before;
 }
 return result.reverse();
}
for(const [h,first] of [[7,5],[6,29]]){
 const a=allCuts(h);
 for(const [n,p,u,v] of a)if(u!==p+(n>=first?16:0)||v!==u)throw [h,n,p,u,v];
 console.log({h,first,threshold:a[first-1][1]+1});
}
```

## Six rows and one bit suffice for the entire finite panel

An independent wheel-free scan across the entire panel, retaining exact diagonals through depth 104 and supplied colors only through six, forces every off-wall value of **row 86** to be at most one. This strengthens the [seven-row reset](https://github.com/eliottcassidy2000/math/blob/e3e5570477f7b095e79e3088212fcefa548b5db6/research/hadamard-gilbreath-seven-rows-threshold-depth86.md). The scan peaks at 197,086 states. It still admits a value 2 at append 358 in each of rows 83–85 as a local prefix; those are not asserted to extend over the full panel.

The companion arithmetic scan retains the exact cumulative candidate endpoint through cut 29, filters it by the measured comparison below 128 at that cut, and then discards it. With six rows its peak is 1,073,346 states and no past wall failure survives through append 115, so in particular the depth-86 wall is binary. Together the scans certify the entire row 86; thereafter XOR gives all remaining finite wall values. No wall colors, wheel tests, extra observations, or individually measured gaps are used. The threshold does pin the endpoint given the residues, as above.

### Screened wall replay (run separately)
```js

function primePanel() {
 const marked=[], composite=new Uint8Array(90000);
 for(let p=2;marked.length<8194;p++) if(!composite[p]) {
   marked.push(p); for(let q=p*p;q<composite.length;q+=p) composite[q]=1;
 }
 if(marked.at(-1)!==84053) throw Error("wrong panel");
 return marked.slice(2).map((p,i)=>(p-marked[i+1])/2);
}
const N=8192, D=114, P=[3,5,7], actual=primePanel();
const step=(old,u)=>{
 const d=[u]; for(let j=0;j<Math.min(old.length,D);j++) d.push(Math.abs(d[j]-old[j]));
 return d;
};


function sparse(K,read,pred={},track=false,depth=64){
 let data=[],live=[{d:[],p:3,bad:false}],peak=1,hot=[],bad=0, witness=Array(depth+1).fill(null);
 const last=29;
 for(let n=1;n<=K;n++){
 data=step(data,actual[n-1]); const next=new Map(), values=new Set();
 for(const {d,p,bad:old} of live)for(let u=data[0]%8||8;u<=36;u+=8){
 const p2=p+2*u;if(n===29&&p2>=128)continue;
 const f=step(d,u).slice(0,depth+1);
 if(f.some((v,j)=>j&&n!==j+1&&read(n,j)&&((v-data[j])&7)))continue;
 
 const bad=track&&(old||(n<=depth+1&&f.at(-1)>1));
 const key=String.fromCharCode(...f)+(n<last?"|"+p2:"")+(bad?"!":"");
 if(!next.has(key))next.set(key,{d:f,p:n<last?p2:0,bad});
 }
 if(values.size)hot.push([n,[...values].sort((a,b)=>a-b),data[depth]]);
 live=[...next.values()];if(!live.length)throw Error("true tape lost");
 peak=Math.max(peak,live.length);
 }
 bad=live.filter(v=>v.bad).length;
 return {peak,hot,bad,witness};
}



const r=sparse(115,(_n,j)=>j<=6,{},true,114);if(r.bad!==0)throw Error("wall");console.log({wallThrough:114,peak:r.peak});
```

### Wheel-free whole-row replay (run separately)
```js

function primePanel() {
 const marked=[], composite=new Uint8Array(90000);
 for(let p=2;marked.length<8194;p++) if(!composite[p]) {
   marked.push(p); for(let q=p*p;q<composite.length;q+=p) composite[q]=1;
 }
 if(marked.at(-1)!==84053) throw Error("wrong panel");
 return marked.slice(2).map((p,i)=>(p-marked[i+1])/2);
}
const N=8192, D=104, P=[3,5,7], actual=primePanel();
const step=(old,u)=>{
 const d=[u]; for(let j=0;j<Math.min(old.length,D);j++) d.push(Math.abs(d[j]-old[j]));
 return d;
};


function sparse(K,read,pred={},track=false,depth=64){
 let data=[],live=[{d:[],p:3,bad:false}],peak=1,hot=[],bad=0, witness=Array(depth+1).fill(null);
 const last=Math.max(0,...Object.keys(pred).map(Number));
 for(let n=1;n<=K;n++){
 data=step(data,actual[n-1]); const next=new Map(), values=new Set();
 for(const {d,p,bad:old} of live)for(let u=data[0]%8||8;u<=36;u+=8){
 const p2=p+2*u;if(pred[n]?.some(q=>p2!==q&&p2%q===0))continue;
 const f=step(d,u).slice(0,depth+1);
 if(f.some((v,j)=>j&&n!==j+1&&read(n,j)&&((v-data[j])&7)))continue;
 for(let j=83;j<=depth&&j<n-1;j++)if(f[j]>1&&!witness[j])witness[j]=[n,f[j]];
 const bad=track&&(old||(n<=depth+1&&f.at(-1)>1));
 const key=String.fromCharCode(...f)+(n<last?"|"+p2:"")+(bad?"!":"");
 if(!next.has(key))next.set(key,{d:f,p:n<last?p2:0,bad});
 }
 if(values.size)hot.push([n,[...values].sort((a,b)=>a-b),data[depth]]);
 live=[...next.values()];if(!live.length)throw Error("true tape lost");
 peak=Math.max(peak,live.length);
 }
 bad=live.filter(v=>v.bad).length;
 return {peak,hot,bad,witness};
}



const r=sparse(N,(_n,j)=>j<=6,{},false,104);if(r.witness[86]||r.peak!==197086)throw Error("bulk");console.log({binaryOffWall:86,peak:r.peak,previous:r.witness.slice(83,86)});
```
