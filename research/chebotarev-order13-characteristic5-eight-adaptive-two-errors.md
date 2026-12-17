# Eight adaptive marked reads correct two wrong points at order 13 over F₂₅

The [sharp fixed budgets](https://github.com/eliottcassidy2000/math/blob/f922ecdeeba1468423906fc52fc1c9e46808ae9c/research/chebotarev-order13-characteristic5-coherent-error-correction.md) require ten marked slots for two arbitrary wrong points. With adaptive queries the exact budget over F₂₅ is **eight**, using **0,1,2,4** as the first four slots. The previous one-error result needed only its last choice adaptive; here no fixed seven-slot prefix can always finish with one chosen eighth slot, and no fixed six-slot prefix can always finish with two choices. The proof here is for points reported in F₂₅; it does not promote the eight-read upper bound to arbitrary extension fields.

## Protocol and lower bound

Model the six inverse classes by the six orbits from the [one-error decoder](https://github.com/eliottcassidy2000/math/blob/e4f6203a85865b03ea4f4be2fcc8d5409bcb0c62/research/chebotarev-order-thirteen-characteristic-five-six-adaptive-reads.md), and permit an arbitrary projective alignment. If the four initial reports have only two distinct values, both errors have been spent (truthful slots cannot agree). Then read the clean quartet 3,5,6,7 from the remaining indices. Fewer than two distinct values is impossible. Otherwise normalize the first three distinct reported points to (0,1,∞). There are **29** possible normalized transcripts. At each state use the first remaining index whose every possible next reply admits a winning continuation, stopping when only one inverse class is present.

For seven-read impossibility (even with arbitrary feedback), report three readings consistent with an honest orbit. Choose an orbit of another class mapped to the same three marked readings by the unique projectivity between their triples. For each of the subsequent adaptive query addresses, output the corresponding point from the first model twice and then the second model twice. Both models remain consistent with at most two errors: this constructs one legal adversarial transcript for any decision tree. Earlier stopping cannot help.

## Replay

For each class start with its canonical sequence and put zero, one or two errors into the fixed prefix. Normalize the whole corrupted candidate transcript as above and apply the same normalization to that model’s future predictions. This produces all consistent aligned models over the field: any initial projective alignment can be undone before introducing the arbitrary errors, and normalizing a triple removes the resulting common projectivity. Retain the remaining error budget *per model*. Two different models that have the same class do not count as ambiguity. The recursion checks every next reply exactly, with no rereads.

```js
const p=5,q=25,L=13;
const mod=x=>((x%5)+5)%5;
const add=(x,y)=>mod(x%5+y%5)+5*mod(Math.floor(x/5)+Math.floor(y/5));
const neg=x=>mod(-(x%5))+5*mod(-Math.floor(x/5)), sub=(x,y)=>add(x,neg(y));
const mul=(x,y)=>{let a=x%5,b=x/5|0,c=y%5,d=y/5|0;return mod(a*c+2*b*d)+5*mod(a*d+b*c);};
const inv=x=>{for(let j=1;j<q;j++)if(mul(x,j)===1)return j;throw x;};
const det=(a,b)=>a===q?(b===q?0:1):b===q?4:sub(a,b);
function norm(x,a,b,c){if(x===c)return q;return mul(mul(det(x,a),det(b,c)),inv(mul(det(x,c),det(b,a))));}
function denorm(y,a,b,c){for(let x=0;x<=q;x++)if(norm(x,a,b,c)===y)return x;throw y;}
function orb(t){let x=0,s=[];for(let i=0;i<L;i++){s.push(x);x=x===q?0:add(x,t)===0?q:neg(inv(add(x,t)));}return x===0&&new Set(s).size===L?s:null;}
let t=0,s;for(;t<q;t++)if(s=orb(t))break;
const S=Array.from({length:6},(_,i)=>s.map((_,j)=>s[(i+1)*j%L]));

const tbl=new Map();
function tr(a,b,c){let k=(a*26+b)*26+c;if(!tbl.has(k))tbl.set(k,Uint8Array.from({length:26},(_,i)=>norm(i,a,b,c)));return tbl.get(k);}
function test(F,details=false){
 const left=Array.from({length:13},(_,i)=>i).filter(i=>!F.includes(i)), groups=new Map();
 for(let c=0;c<S.length;c++){
 const seq=F.map(i=>S[c][i]), raw=seq.slice();
 const keep=(e)=>{ if(new Set(raw).size<3)return;
  const [a,b,d]=new Set(raw),t=tr(a,b,d);
  const key=raw.reduce((v,x)=>26*v+t[x],0);
  const g=groups.get(key)??[];if(!g.length)groups.set(key,g);
  g.push([c,2-e,left.map(j=>t[S[c][j]])]);
 };
 keep(0);
 for(let i=0;i<F.length;i++)for(let a=0;a<26;a++)if(a!==seq[i]){
 raw[i]=a;keep(1);
 for(let j=i+1;j<F.length;j++)for(let b=0;b<26;b++)if(b!==seq[j]){
 raw[j]=b;keep(2);raw[j]=seq[j];}
 raw[i]=seq[i];}
 }


 let amb=0,fail=0,stats=Array(left.length).fill(0);
 function cls(g){return g.every(x=>x[0]===g[0]?.[0]);}
 function last(g,j){
 let a=-1,seen=new Int8Array(26).fill(-1);
 for(const [cl,e,w] of g)if(e>0){if(a>=0&&a!==cl)return false;a=cl;}
 for(const [cl,e,w] of g)if(!e){if((a>=0&&a!==cl)||(seen[w[j]]>=0&&seen[w[j]]!==cl))return false;seen[w[j]]=cl;}
 return true;
 }
 function step(g,j,z){return g.flatMap(([cl,e,w])=>e>0||w[j]===z?[[cl,e-(w[j]!==z),w]]:[]);}
 function won(g,mask,D){
 if(cls(g))return true;
 for(let j=0;j<left.length;j++)if(!(mask>>j&1)){
 if(D===1){if(last(g,j))return true;continue;}
 const freq=new Uint16Array(26);for(const [cl,e,w] of g)freq[w[j]]+=e?2:1;
 const ys=Array.from({length:26},(_,x)=>x).sort((a,b)=>freq[b]-freq[a]);
 let ok=true;for(const y of ys)if(!won(step(g,j,y),mask|1<<j,D-1)){ok=false;break;}
 if(ok)return true;
 }return false;
 }
 for(const [key,g] of groups){
 if(cls(g))continue;amb++;
 if(!won(g,0,4)){fail++;throw {F,key,fail};}
 }

 return {F,groups:groups.size,amb,stats,fail};
}

console.log(test([0,1,2,4],true));
if(new Set(S.map(s=>norm(s[7],s[3],s[5],s[6]))).size!==6)
 throw Error("duplicate-prefix cleanup quartet");
```
The declared output has 29 groups, 29 ambiguous prefixes, and zero failures. For independent short-prefix exclusion, apply the same candidate enumeration to all six- or seven-element prefixes, then run the same exact recurrence with two or one remaining queries respectively. Affine permutations of the 13 indices preserve the model up to permuting classes and projectivities, leaving 14 prefix orbits in each case; none succeeds under those restrictions. This uses the same per-model error budget after every report, rather than merely finding bad quartets. This is marked observation on a finite projective line, not an extraction of those marks from Chebotarev splitting types.