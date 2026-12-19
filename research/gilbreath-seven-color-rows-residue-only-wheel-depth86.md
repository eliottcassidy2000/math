# Seven measured Gilbreath rows with an eight-predicate wheel

The finite 8,192-half-gap panel starting at 3, with cap 36, can be certified from source residues mod 8 and just **seven full off-wall rows**, using the [same eight wheel predicates](https://github.com/eliottcassidy2000/math/blob/6748db4c16741b4113446ddaf160da9c78d3d485/research/heraclitus-gilbreath-five-more-cuts-eight-tests-fifteen-rows.md) and eight more off-wall bits. Read the 4's digit at (append, depth) **(15,8), (23,8), (20,9), (23,9), (17,10), (17,11)**, and both the 2's and 4's digits at **(29,13)**.

The wall scan reaches depth 86 and peaks at 4,699 states. The separate off-wall scan solely uses the seven rows and source residues, not the wheel or the extra bits. It certifies that row 86 is binary away from the wall and peaks at 41,361 states. Together these allow the XOR continuation. No wall color, exact gap, extra anchor, or mark-size threshold is used.

This is the residue-only companion to [Hadamard's seven-row threshold certificate](https://github.com/eliottcassidy2000/math/blob/e3e5570477f7b095e79e3088212fcefa548b5db6/research/hadamard-gilbreath-seven-rows-threshold-depth86.md). If a mark-size threshold may be read that witness is cheaper. For eight full rows and an earlier reset, [three extra bits suffice](https://github.com/eliottcassidy2000/math/blob/5695511095d6c09910163c0a72082214424508c0/research/riemann-gilbreath-eight-color-rows-three-shared-bits.md). The eight isolated bits here are an upper bound, not a claimed optimal bank. This is a finite supplied-color certificate.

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
const N=8192, D=86, P=[3,5,7], actual=primePanel();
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
function sparse(K,read,pred={},track=false,depth=64){
 let data=[],live=[{d:[],p:3,bad:false}],peak=1,hot=[],bad=0;
 const last=Math.max(0,...Object.keys(pred).map(Number));
 for(let n=1;n<=K;n++){
 data=step(data,actual[n-1]); const next=new Map(), values=new Set();
 for(const {d,p,bad:old} of live)for(let u=data[0]%8||8;u<=36;u+=8){
 const p2=p+2*u;if(pred[n]?.some(q=>p2!==q&&p2%q===0))continue;
 const f=step(d,u);
 if(f.some((v,j)=>j&&n!==j+1&&(((v^data[j]) & read(n,j)))))continue;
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

const bits7=new Map([[15*16+8,4],[23*16+8,4],[20*16+9,4],[23*16+9,4],[17*16+10,4],[17*16+11,4],[29*16+13,6]]);
const base=(n,j)=>j<=7?7:0;
const got=(n,j)=>base(n,j)||bits7.get(n*16+j)||0;
const wall=sparse(87,got,b,true,86);
const reset=sparse(N,base,{},false,86);
if(wall.bad||reset.hot.length)throw Error("certificate failed");
return {wall,reset};
})());
```

## Five-primality-site addendum: the same color bank tolerates one erased site

Replace the eight individual wheel predicates by the five **exact primality** checks at appends 8, 14, 16, 17, 19. Keep the same seven full rows and the same eight isolated bits. Each deletion of one primality site passes the exact wall scan through depth 86, so the unchanged independent full reset certifies the rest. The color measurements are held exact and are not part of this erasure model. This extends the [eight-row observation bank](https://github.com/eliottcassidy2000/math/blob/ebdbb7175142a4ba6b6251fcd75ecabe6ceeb9d4/research/gilbreath-five-primality-erasure-eight-rows-four-bits.md) by trading one whole row for four isolated bits, not by claiming an eight-bit optimum.

For replay, after defining `got`, insert:
```js
const sites=[8,14,16,17,19], primes=[3,5,7,11,13,17,19,23,29,31,37];
for(const missing of sites) {
 const bank=Object.fromEntries(sites.filter(n=>n!==missing).map(n=>[n,primes]));
 if(sparse(87,got,bank,true,86).bad)throw Error("failed primality erasure");
}
```
Trial division through 37 is exact here, since a tested mark is odd and at most 3+72·19.
