# Exact mixed startup erasures: four, six, and eight observations

The [nine-row startup and reset verifier](https://github.com/eliottcassidy2000/math/blob/435d18dd223415fcd06dba0e03b77d2c15d8f993/research/gilbreath-four-site-wheel-nine-color-rows-full-reset.md) allows deletion of a primality site in a five-site bank while keeping one extra color bit. If a flagged erasure may instead delete **either type of startup observation**, the exact menu costs are **4 clean, 6 for one erasure, and 8 for two erasures**. The menu of nine contains the seven primality sites {8,10,14,16,17,19,22}, and the 2's and 4's color bits at row 13, append 29. Even all nine fail against three erasures. These are sharp within this menu and fixed verifier, with the supplied nine full off-wall rows and source residues held exact; erasures do not apply to those baseline inputs.

| Erasures | Minimum | Number of minimum banks | Example |
|---:|---:|---:|---|
| 0 | 4 | 7 | {10,14,16,19}, all prime checks |
| 1 | 6 | 3 | {8,10,14,17,19,22}, all prime checks |
| 2 | 8 | 2 | all seven prime checks and either one of the two color bits |
| 3 | impossible in this menu | 0 | — |

The other two one-erasure banks are {8,14,16,17,19} with either color bit. In particular the earlier five-sites-plus-one-bit bank is robust even when the erased item is the color bit: the five clean primality checks suffice. The two-erasure result holds against any allowed mix of losses, not one predetermined pair. A primality site is a single yes/no predicate here, not a count of the divisibility subtests implementing it. All candidate endpoints at these sites are at most 3+72·22=1587, so wheel tests through 37 are exact primality tests for the odd candidates in the scan.

## Simultaneous replay of every clean subset

Give a diagonal state a 512-bit tag. Bit i is on when some path to that state survives the corresponding subset of the nine optional tests. On a transition, clear every bit for banks containing an observed test that this candidate fails. On merging equal states, OR tags, keeping the cumulative reconstructed prime until its last possible check and preserving the past-wall-failure flag. At append 84, OR the tags of all bad states. The result describes exactly the failing clean subsets, so checking every deletion from each bank proves the robust optima. The computation never reads a wall color. The separate [wheel-free nine-row verifier](https://github.com/eliottcassidy2000/math/blob/435d18dd223415fcd06dba0e03b77d2c15d8f993/research/gilbreath-four-site-wheel-nine-color-rows-full-reset.md) certifies the off-wall row-83 reset independently, completing the finite panel for every successful mixed bank.

~~~js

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

const sites=[8,10,14,16,17,19,22],ps=[3,5,7,11,13,17,19,23,29,31,37],C=sites.length+2;
const B=1<<C,full=(1n<<BigInt(B))-1n,kill=Array(C).fill(0n);
for(let a=0;a<B;a++)for(let i=0;i<C;i++)if(a>>i&1)kill[i]|=1n<<BigInt(a);
let data=[],live=[{d:[],p:3,bad:false,m:full}],peak=0;
for(let n=1;n<=84;n++){
 data=step(data,actual[n-1]);const next=new Map(),j=sites.indexOf(n);
 for(const {d,p,bad,m} of live)for(let x=data[0]&7||8;x<=36;x+=8){
  const f=step(d,x).slice(0,84);
  if(f.some((x,j)=>j&&j<=9&&n!==j+1&&((x^data[j])&7)))continue;
  const P=p+2*x,q=n<sites.at(-1)?P:0;
  let z=m;
  if(j>=0&&ps.some(l=>P!==l&&P%l===0))z&=~kill[j];
  if(n===29){const x=f[13]^data[13];if(x&2)z&=~kill[C-2];if(x&4)z&=~kill[C-1];}
  const b=bad||f.at(-1)>1,k=String.fromCharCode(...f)+"|"+q+(b?"!":"");
  const y=next.get(k);if(y)y.m|=z;else next.set(k,{d:f,p:q,bad:b,m:z});
 }
 live=[...next.values()];peak=Math.max(peak,live.length);
}
let bad=0n;for(const x of live)if(x.bad)bad|=x.m;
const names=[...sites,"row13@29:2","row13@29:4"], dec=a=>names.filter((_,i)=>a>>i&1);
const ok=a=>!(bad>>BigInt(a)&1n);
function survives(a,e){
 if(!ok(a))return false;
 if(!e)return true;
 for(let b=a;b;b&=b-1)if(!survives(a^(b&-b),e-1))return false;
 return true;
}
let results=[];
for(let e=0;e<=3;e++){
 let min=C+1,opts=[];
 for(let a=0;a<B;a++){
  const n=dec(a).length;if(n>min||!survives(a,e))continue;
  if(n<min){min=n;opts=[];}opts.push(dec(a));
 }
 results.push({e,min,opts});
}
if(peak!==38905||String(results.map(x=>x.min))!=="4,6,8,10"||
 String(results.map(x=>x.opts.length))!=="7,3,2,0")throw Error("menu census");
console.log({peak,results});

~~~

Archive connections: [the six-chunk erasure banks](https://github.com/eliottcassidy2000/math/blob/45006b6184a5f6354feadb98c27a573563b65b0c/research/gilbreath-six-chunk-adaptive-erasure-banks.md) separate a supported erasure pattern from an optimum; [the width-eleven sparse wheel](https://github.com/eliottcassidy2000/math/blob/4eba46d05b7647b6bf953d02338edb255fe58726/research/gilbreath-width-eleven-sparse-wheel-and-prime-ambiguity.md) prices named arithmetic predicates separately; [the two-erasure packet census](https://github.com/eliottcassidy2000/math/blob/9fa52d2a290b7e2cdedc46585da438a6be00dfca/research/gilbreath-two-erasure-packet-census.md) works in a different transmission model, with erasures at each cut rather than in this small startup bank. None implies an unbounded prime-gap claim.
