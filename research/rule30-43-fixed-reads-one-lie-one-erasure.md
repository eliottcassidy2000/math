# A 43-read fixed Rule 30 bank for one lie and one erasure

Start from the 44-read dyadic parent keeping mod-16 grid residues {0, 1, 2, 4, 5, 6, 8, 10, 11, 12, 14}. Delete grid indices **4 and 60**, and insert the single off-grid offset **undefined**. The 43 resulting fixed reads have exact distance 4, correcting one arbitrary wrong report and one marked erasure. The [44-read optimality among whole-class punctures](rule30-mod16-exact-mixed-error-erasure-table.md) is unaffected; the new set is not a union of those classes.

For the exact checker, a parent comparison is normalized as first phase below 1024, second phase larger. Common translation by 1024 rotates its 64-bit disagreement mask. Independently evaluate the off-grid read on each pair of **actual translated phases**. At most 22 of the parent reads are omitted, so any original pair of distance >26 has at least five even without the insertion. Also, when the original disagreement mask occupies at least twelve mod-16 classes, it has at least seven hits on the eleven kept classes before the extra two omissions, hence at least five afterward. These two reductions leave 269,675 normalized representatives, each checked under all 64 translations (the half-period globally complements). Twenty of the translated representatives fall to distance three after puncture and are all repaired by the inserted offset. For the resulting bank phases 1024 and 50063 give distance four. This is an upper bound, not an unrestricted optimum.

~~~js
const result=(()=>{
const P=[0,1,2,4,5,6,8,10,11,12,14],omit=[4,60],extra=11107;
const N=131072,h=1024,W=new Uint8Array(N),L=new Uint32Array(N),R=new Uint32Array(N);let x=1n;
for(let i=0;i<N;i++){W[i]=Number(x>>41n&1n);x=(x^((x<<1n)|(x<<2n)))&((1n<<42n)-1n);}
for(let i=0;i<N/2;i++)if(W[i]===W[i+N/2])throw Error("period");
for(let a=0;a<N;a++)for(let j=0;j<64;j++)if(W[(a+h*j)&(N-1)])(j<32?L:R)[a]|=1<<(j&31);
function pc(x){x-=(x>>>1)&0x55555555;x=(x&0x33333333)+((x>>>2)&0x33333333);return Math.imul((x+(x>>>4))&0x0f0f0f0f,0x01010101)>>>24;}
const bank=Array.from({length:64},(_,j)=>j).filter(j=>P.includes(j&15)&&!omit.includes(j));
if(bank.length!==42||extra%h===0)throw Error("bank");
const M=Array.from({length:64},(_,s)=>bank.reduce(([u,v],j)=>{let i=(j+s)&63;return i<32?[u|1<<i,v]:[u,v|1<<(i-32)];},[0,0]));
let near=0, min=64, wit=null,needed=0;
for(let a=0;a<h;a++)for(let b=a+1;b<N;b++){
 const l=L[a]^L[b],r=R[a]^R[b],o=l|r;
 if(pc((o|o>>>16)&65535)>=12)continue;
 const d=pc(l)+pc(r);if(d>26)continue;near++;
 for(let g=0;g<64;g++){
  const [u,v]=M[g];let k=pc(l&u)+pc(r&v);
  if(k===3)needed++;
  let A=(a+h*g)&(N-1),B=(b+h*g)&(N-1);
  k+=W[(A+extra)&(N-1)]^W[(B+extra)&(N-1)];
  if(k<4)throw Error([a,b,g,k]);
  if(k<min){min=k;wit=[a,b,g];}
 }
}
return {near,min,wit,needed};
})();
if(result.min!==4||result.needed!==20||result.near!==269675)throw Error(JSON.stringify(result));
console.log(result);
~~~

This is a second exact instance of the [off-grid repair principle](rule30-dyadic-one-off-grid-59-reads.md): for the added read, pairs with the same old disagreement mask must still be tested at their own translated phases.
