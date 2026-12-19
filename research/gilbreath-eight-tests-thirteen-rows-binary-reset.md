# Eight wheel predicates and 13 color rows certify the whole Gilbreath panel

On the first 8,192 half-gaps beginning at prime 3, **eight divisibility tests and measured off-wall colors through row 13** certify every wall height and an entirely binary row at **depth 83**. No exact gap, extra prime anchor, wall color, or color after row 13 is supplied. Source residues modulo 8 and cap 36 are supplied as in earlier observers. This is a finite certificate, not a proof of the unrestricted conjecture.

Use the [eight-test bank from cuts through 13](https://github.com/eliottcassidy2000/math/blob/6748db4c16741b4113446ddaf160da9c78d3d485/research/heraclitus-gilbreath-five-more-cuts-eight-tests-fifteen-rows.md): mod 3 at cuts 5,7,10,12,13; mod 5 at cuts 8,12; mod 7 at cut 8. The [previous full-reset witness](https://github.com/eliottcassidy2000/math/blob/c298b6bec1bcb25a708d7f1fb6636bb94e2c77fb/research/gilbreath-ten-wheel-predicates-fifteen-rows-binary-reset.md) used ten tests and off-wall colors through row 15. A [separate shallow-depth result](https://github.com/eliottcassidy2000/math/blob/999cc4be43a66a770e100626c0c9dda5a89973e8/research/gilbreath-wall-free-wheel-depth-thirteen-sharp.md) handled only the initial 64 positive-depth wall cells for the smaller cut menus.

## Joining the wall and the reset

After each append, keep the actual integer right diagonal down to depth 83. The next diagonal is computed by consecutive absolute differences, so equal retained diagonals have identical futures under any identical sequence of appended source symbols. Compare to the measured data only at off-wall sites at depths 1–13; the source residue fixes the allowed input alphabet at each append.

* The early scan goes to append 84. Apply the eight named tests using the phase of the reconstructed prime mark and keep a permanent bad-wall flag. A flag is set by any wall height greater than one, including the first source height. No bad state survives; the peak is 4,699 states.
* The bulk scan uses no wheel tests or wall measurements at all. For every append after 84 the depth-83 off-wall entry is at most one in every live state. The peak is 8,556 states. This separately certifies the entire off-wall part of row 83.
* Row 83 is therefore binary everywhere. Integer absolute differences agree with XOR on binary values, so all subsequent rows stay binary and the later Gilbreath wall requires no further measurements.

Primality is used only for the eight finite predicates: a mark divisible by a testing prime is rejected unless it equals that prime. Before the final cut, retain the exact mark up to 7 and its residue modulo 105 above 7; positivity means a mark above 7 can never again equal a wheel prime. The actual prime sequence satisfies each predicate, so it is never pruned. The two scans handle disjoint requirements and do not exchange any unmeasured height.

## Standalone replay

Only rows through depth 13 are formed from the exact input while staging measured residues. The two observers do not read the staged wall entries.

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

const N=8192,H=13,D=83,actual=primePanel();
const bank=new Map([[5,[3]],[7,[3]],[8,[5,7]],[10,[3]],[12,[3,5]],[13,[3]]]);
function step(old,u,limit){
 const d=[u];
 for(let i=0;i<Math.min(old.length,limit);i++)d.push(Math.abs(d[i]-old[i]));
 return d;
}
function scan(K,screen){
 let data=[], live=[{d:[],mark:3,bad:false}], peak=1, off=0;
 for(let n=1;n<=K;n++){
  data=step(data,actual[n-1],H);const next=new Map();
  for(const {d,mark,bad} of live)for(let u=(data[0]&7)||8;u<=36;u+=8){
   const p=mark+2*u;
   if(screen&&bank.get(n)?.some(q=>p!==q&&p%q===0))continue;
   const f=step(d,u,D);
   if(f.some((x,j)=>j>0&&j<=H&&n!==j+1&&((x-data[j])&7)))continue;
   const danger=screen&&(bad||f.at(-1)>1);
   if(n>D+1)off=Math.max(off,f[D]);
   const phase=screen&&n<13?(p<=7?p:8+p%105):0;
   const key=String.fromCharCode(...f)+"|"+phase+"|"+Number(danger);
   if(!next.has(key))next.set(key,{d:f,mark:phase?p:0,bad:danger});
  }
  live=[...next.values()];if(!live.length)throw Error("empty frontier");
  peak=Math.max(peak,live.length);
 }
 return {bad:live.filter(s=>s.bad).length,peak,off};
}
const early=scan(D+1,true),bulk=scan(N,false);
if(early.bad!==0||early.peak!==4699||bulk.off!==1||bulk.peak!==8556)throw Error(JSON.stringify({early,bulk}));
return {early,bulk};

})());
```
