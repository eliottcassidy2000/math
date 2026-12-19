# Seven extra raw color bits are sharp for the eight-row double-erasure startup

[Euler's seven-bit bank](https://github.com/eliottcassidy2000/math/blob/def2f3851caea73675b98015830738a29da9a933/research/euler-gilbreath-eight-row-seven-bit-double-erasure.md) tolerates one missing prime site and one missing extra color bit simultaneously. Its earlier lower bound kept four original color positions fixed. The same count **seven is optimal even when all seven color positions can be changed**, within the fixed raw-bit menu and startup verifier.

The held inputs are eight full off-wall rows, supplied source residues, the cap 36, and the five primality sites {8,14,16,17,19} with any one of those observations missing. The extra menu consists of the two nonparity bits at every permitted off-wall position in rows 9–13 through append 84. One selected extra bit may also be erased. The verifier certifies startup through wall depth 83; the independent eight-row global off-wall reset closes the finite panel. This is not a lower bound for XOR reports or other physical observation menus.

## Eighteen explicit path constraints suffice

For each erased primality site, use the same exact diagonal, retained prime phase, and past-wall-bad flag. At each state keep the least number of discrepancies with the current proposed raw bank, together with one full disagreement mask for a path realizing that count. A higher count is irrelevant to future feasibility, so a bad path is found exactly when one can survive one color erasure. Any such rejected path gives a constraint: the raw bank must hit its full disagreement mask at least twice. These constraints do **not** fix or privilege any of the original four bits.

On a collected finite list of masks, columns with the same incidence signature are interchangeable; keep two representatives per signature (never more are needed for a two-hit demand). The exact search branches on an unsatisfied constraint and prunes by disjoint remaining supports with their outstanding multiplicities. If a cheaper provisional bank passes this finite list but fails the full diagonal observer, add the returned mask and repeat. Eight rounds suffice; the final 18 inclusion-minimal masks have 79 nonempty incidence classes, and the search rules out every six-bit bank. The published seven-bit bank passes each of the five full scans independently. This combines a finite exact lower witness with a separate positive replay, rather than assuming that the 18 masks contain every bad history.

For comparison, [the four-physical-coordinate linear packet](https://github.com/eliottcassidy2000/math/blob/a9bd74f9823e5866cfc4daf3db2d60962fbe2c03/research/gilbreath-four-physical-bits-optimal-linear-packet.md) allows XORs and loses a *transmitted report*, not a raw coordinate; its smaller count is a different resource model.

## Replay

~~~js
const text = x => console.log(JSON.stringify(x));
const store = () => {};
function primePanel() {
 const marked=[], composite=new Uint8Array(90000);
 for(let p=2;marked.length<8194;p++) if(!composite[p]) {
   marked.push(p); for(let q=p*p;q<composite.length;q+=p) composite[q]=1;
 }
 if(marked.at(-1)!==84053) throw Error("wrong panel");
 return marked.slice(2).map((p,i)=>(p-marked[i+1])/2);
}
const N=8192, D=100, P=[3,5,7], actual=primePanel();
const step=(old,u)=>{
 const d=[u]; for(let j=0;j<Math.min(old.length,D);j++) d.push(Math.abs(d[j]-old[j]));
 return d;
};

const pp=[3,5,7,11,13,17,19,23,29,31,37], sites=[8,14,16,17,19], menu=[];
for(let n=11;n<=84;n++)for(let j=9;j<=13;j++)if(j<n-1)for(let b of [2,4])menu.push([n,j,b]);
const menuAt=Array.from({length:85},()=>[]);
menu.forEach(([n,j,b],i)=>menuAt[n].push([j,b,1n<<BigInt(i)]));
function find(drop,B,weight=0){
 let data=[],live=[{d:[],p:3,bad:false,dis:0n,miss:0}];
 for(let n=1;n<=84;n++){
  data=step(data,actual[n-1]);let next=new Map();const checks=sites.includes(n)&&n!==drop;
  for(let {d,p,bad,dis,miss} of live)for(let u=data[0]&7||8;u<=36;u+=8){
   let mark=p+2*u;if(checks&&pp.some(q=>mark!==q&&mark%q===0))continue;
   const f=step(d,u).slice(0,84);
   if(f.some((x,j)=>j&&j<=8&&n!==j+1&&((x^data[j])&7)))continue;
   let mask=0n;for(let [j,b,bit] of menuAt[n])if((f[j]^data[j])&b)mask|=bit;
   const lost=miss+pop(mask&B);if(lost>weight)continue;
   const H=bad||f.at(-1)>1, phase=n<19?mark:0,k=String.fromCharCode(...f)+"|"+phase+"|"+Number(H);
   if(!next.has(k)||next.get(k).miss>lost)next.set(k,{d:f,p:phase,bad:H,dis:dis|mask,miss:lost});
  }
  live=[...next.values()];
 }
 return live.filter(x=>x.bad).map(x=>x.dis);
}

function pop(m){let n=0;for(;m;m&=m-1n)n++;return n;}

const keep=[[17,10,2],[22,11,2],[25,11,2],[29,13,2]], toMask=A=>menu.reduce((s,x,i)=>A.some(y=>String(x)===String(y))?s|1n<<BigInt(i):s,0n);
const initial=toMask(keep),witness=[];
function add(m){
 if(pop(m)<2)throw Error("infeasible menu");
 if(witness.some(x=>(x&m)===x))return false;
 for(let i=witness.length-1;i>=0;i--)if((witness[i]&m)===m)witness.splice(i,1);
 witness.push(m);return true;
}
for(const j of sites)for(const m of find(j,initial,1))add(m);
function multi(){
 let active=witness.reduce((a,b)=>a|b,0n),cols=new Map(),vals=[];
 for(let m=active;m;m&=m-1n){
   const x=m&-m;let sig=0n;
   witness.forEach((w,i)=>{if(w&x)sig|=1n<<BigInt(i);});
   const a=cols.get(sig)||[];if(a.length<2){a.push(x);cols.set(sig,a);}
 }
 const masks=witness.map(()=>0n);
 for(const [sig,ls] of cols)for(const x of ls){
   const b=1n<<BigInt(vals.length);vals.push(x);
   for(let i=0;i<witness.length;i++)if((sig>>BigInt(i))&1n)masks[i]|=b;
 }
 let bestCost=7,best=null,nodes=0,seen=new Set();
 function go(S,k){
   if(k>=bestCost||seen.has(S))return;seen.add(S);nodes++;
   let obs=[];
   for(const m of masks){const need=2-pop(m&S);if(need>0)obs.push([m&~S,need]);}
   if(!obs.length){bestCost=k;best=S;return;}
   obs.sort((a,b)=>(pop(a[0])-a[1])-(pop(b[0])-b[1]));
   let lb=0,u=0n;
   for(const [m,d] of obs)if(!(m&u)){lb+=d;u|=m;}
   if(k+lb>=bestCost)return;
   let m=obs[0][0];while(m){const b=m&-m;m^=b;go(S|b,k+1);}
 }
 go(0n,0);
 const out=best===null?null:vals.reduce((a,x,i)=>(best>>BigInt(i))&1n?a|x:a,0n);
 return {cost:bestCost,out,nodes,classes:cols.size};
}
for(let t=0;t<80;t++){
 const m=multi();text({t,clauses:witness.length,cost:m.cost,classes:m.classes,nodes:m.nodes,bank:m.out===null?null:menu.filter((_,i)=>m.out>>BigInt(i)&1n)});
 if(m.cost===7||m.out===null){store("eightGlobal",{witness:witness.map(String),m:{...m,out:null},exhausted:true});break;}
 let more=false;
 for(const d of sites)for(const f of find(d,m.out,1))more=add(f)||more;
 if(!more){store("eightGlobal",{witness:witness.map(String),bank:menu.filter((_,i)=>m.out>>BigInt(i)&1n),exhausted:true});break;}
}

const final = multi();
if(final.cost!==7 || witness.length!==18 || final.classes!==79)throw Error("lower bound");
const seven=toMask([[17,10,2],[22,11,2],[25,11,2],[29,13,2],[17,11,4],[23,13,4],[29,13,4]]);
if(pop(seven)!==7||sites.some(d=>find(d,seven,1).length))throw Error("upper bound");
~~~

Archive links: [the exact mixed startup menu](https://github.com/eliottcassidy2000/math/blob/ba02fce4b8c7bcc02b84be5135962f84b9fa0327/research/gilbreath-startup-mixed-erasure-menu-exact.md) prices hypothetical erasures in two types of input; [the old six-chunk erasure banks](https://github.com/eliottcassidy2000/math/blob/45006b6184a5f6354feadb98c27a573563b65b0c/research/gilbreath-six-chunk-adaptive-erasure-banks.md) separate a fixed bank from a full-menu lower bound; [the sparse endpoint wheel](https://github.com/eliottcassidy2000/math/blob/4eba46d05b7647b6bf953d02338edb255fe58726/research/gilbreath-width-eleven-sparse-wheel-and-prime-ambiguity.md) keeps named arithmetical constraints before projecting to a count. The color tape and cap remain finite supplied data.
