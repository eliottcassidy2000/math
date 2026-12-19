# The three-bit Gilbreath startup bank cannot be linearly compressed

In the [eight-row, three-extra-bit finite certificate](https://github.com/eliottcassidy2000/math/blob/7e684cd4b2cd96d1bf3bb90866d238d0447ea100/research/gilbreath-eight-color-rows-three-extra-bits-sharp.md), fix the eight wheel predicates and the three named extra bits. **Every nonzero three-bit discrepancy is realized by a bad tape** that passes the supplied base inputs. All seven tapes rejoin the exact measured diagonal through row 13 at append 84. They thus continue to the end without later base observations distinguishing them. The result concerns linear reports from these three physical addresses, not XORs touching different addresses or nonlinear reports.

The consequence is sharper than the earlier lower bound against two raw reads: a linear map from these three bits to fewer than three reports has a nonzero kernel. The corresponding bad tape produces the very same reports as the measured tape. Thus three noiseless XOR reports are necessary as well as sufficient. For a fixed bank that must tolerate one flagged erasure, the optimum is four (send the three bits and parity). To tolerate two flagged erasures, or detect and correct one unflagged error, the optimum is six: the report map must have distance at least three, and a binary code with eight words and this distance cannot have length five since radius-one balls require 8×6>32 points. Six reports are obtained by evaluating all seven nonzero binary linear forms and omitting one; for each nonzero input discrepancy, at least three of the six forms still differ. These are report counts, not reductions in physical reads.

The certificate uses measured residues of a finite prime-gap panel and does not prove Gilbreath's conjecture.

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

const words=[[1,1,2,1,18,9,18,27,1,35,26,9,18,35,35,9,35,18,1,27,18,35,36,10,1,2,1,10,15,2,11,1,13,1,11,19,10,19,11,1,13,1,10,1,6,6,2,1,2,3,1,5,3,3,3,1,3,2,1,5,7,2,1,2,7,3,5,1,2,3,4,3,3,2,3,4,2,4,5,1,5,1,3,2],[1,1,2,1,18,9,18,27,1,35,26,9,18,35,35,9,35,18,9,35,26,27,36,10,1,18,9,18,23,10,19,9,21,9,19,11,2,11,19,9,21,9,18,9,14,14,10,9,10,11,9,5,3,3,3,1,3,2,1,5,7,2,1,2,7,3,5,1,2,3,4,3,3,2,3,4,2,4,5,1,5,1,3,2],[1,1,10,1,18,9,18,27,1,27,18,9,18,27,27,9,27,18,1,35,18,27,28,10,9,18,1,2,15,10,11,9,5,1,3,3,2,3,3,1,5,1,2,1,6,6,2,1,2,3,1,5,3,3,3,1,3,2,1,5,7,2,1,2,7,3,5,1,2,3,4,3,3,2,3,4,2,4,5,1,5,1,3,2],[1,1,2,1,18,9,18,27,1,35,26,9,18,35,35,1,35,18,9,35,26,35,36,18,9,18,1,2,15,10,11,9,5,1,3,3,2,3,3,1,5,1,2,1,6,6,2,1,2,3,1,5,3,3,3,1,3,2,1,5,7,2,1,2,7,3,5,1,2,3,4,3,3,2,3,4,2,4,5,1,5,1,3,2],[1,1,2,1,18,9,18,27,1,35,26,9,18,35,35,9,27,18,9,35,26,35,36,10,1,10,9,18,23,10,19,9,21,9,19,11,2,11,19,9,21,9,18,9,14,14,10,9,10,11,9,5,3,3,3,1,3,2,1,5,7,2,1,2,7,3,5,1,2,3,4,3,3,2,3,4,2,4,5,1,5,1,3,2],[1,1,2,1,18,9,18,27,1,35,26,9,18,35,35,1,35,18,9,35,26,27,36,10,1,18,9,18,23,10,19,9,21,9,19,11,2,11,19,9,21,9,18,9,14,14,10,9,10,11,9,5,3,3,3,1,3,2,1,5,7,2,1,2,7,3,5,1,2,3,4,3,3,2,3,4,2,4,5,1,5,1,3,2],[1,1,2,1,18,9,18,27,1,35,26,9,18,35,35,9,27,18,9,27,18,27,36,18,9,18,9,10,15,2,11,1,13,1,11,19,10,19,11,1,13,1,10,1,6,6,2,1,2,3,1,5,3,3,3,1,3,2,1,5,7,2,1,2,7,3,5,1,2,3,4,3,3,2,3,4,2,4,5,1,5,1,3,2]],pts=[[19,10,1],[23,11,1],[29,13,2]];
const got=words.map(tape=>{
 let d=[],a=[],p=3,bad=false,m=0;
 for(let i=0;i<tape.length;i++){
  const n=i+1,u=tape[i];p+=2*u;
  if(u<1||u>36||((u^actual[i])&7)||bank.get(n)?.some(q=>p!==q&&p%q===0))throw Error("invalid source");
  d=step(d,u,83);a=step(a,actual[i],13);
  if(d.at(-1)>1)bad=true;
  for(let j=1;j<=8&&j<a.length;j++)if(n!==j+1&&((d[j]^a[j])&7))throw Error("bad base color");
  pts.forEach(([cut,row,b],j)=>{if(cut===n)m|=(((d[row]^a[row])>>b)&1)<<j;});
 }
 if(!bad||!a.every((x,j)=>d[j]===x))throw Error("not a bad splice");
 return m;
});
if(got.join()!=="1,2,3,4,5,6,7")throw Error(got);
return got;
})());
```
