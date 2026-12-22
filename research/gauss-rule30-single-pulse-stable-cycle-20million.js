// Exact finite replay (node). Default 20,000,000 layers; optional argv[2] >= 5501.
// Rule30 inverse gate; each cycle output is phased by its depth-local state.
const G=[0,2,3,3,2,0,1,1];
function cycles(R){let seen=0,out=[];for(let s=0;s<4;s++)if(!(seen>>s&1)){let p=[],x=s;while(!(seen>>x&1)&&!p.includes(x)){p.push(x);x=R[x]}for(let y of p)seen|=1<<y;if(p.includes(x))out.push(p.slice(p.indexOf(x)))}return out}
function traceLift(parent){let P=parent.out.length,R=[0,1,2,3];for(let b of parent.out)for(let j=0;j<4;j++)R[j]=G[4*b+R[j]];
 let cand=[],idx=new Int32Array(P*4).fill(-1),phaseidx=new Int32Array(P*4);
 for(let cyc of cycles(R)){let u=Math.min(...cyc),seq=new Uint8Array(P*cyc.length),out=new Uint8Array(seq.length),c=cand.length;for(let j=0;j<seq.length;j++){seq[j]=u;idx[4*(j%P)+u]=c;phaseidx[4*(j%P)+u]=j;u=G[4*parent.out[j%P]+u];out[j]=u>>1}cand.push({seq,out,trace:[]})}
 for(let C of cand)for(let j=0;j<C.out.length;j++){let u=C.seq[j],r=parent.trace[j%P],W=r.word,L=W.length,word=new Uint8Array(L+4*P+1);for(let k=0;k<L;k++){u=G[4*W[k]+u];word[k]=u>>1}let pp=r.p,dest;while((dest=idx[4*pp+u])<0){u=G[4*parent.out[pp]+u];word[L++]=u>>1;pp=(pp+1)%P;if(L>=word.length)throw Error("settling failure")}C.trace.push({word:word.subarray(0,L),c:dest,p:phaseidx[4*pp+u]})}
 let adj=cand.map(C=>[...new Set(C.trace.map(r=>r.c))]);function reach(i){let q=[i],s=new Set(q);for(let j of q)for(let v of adj[j])if(!s.has(v)){s.add(v);q.push(v)}return s}let keep=[];for(let i=0;i<cand.length;i++){let r=reach(i);if([...r].every(j=>reach(j).has(i)))keep.push(i)}
 if(keep.length!==1)throw Error("multi-cycle or multiple sinks");return {sink:cand[keep[0]],cand,keep,adj}
}
let parent={out:Uint8Array.of(0),trace:[{word:Uint8Array.of(1),c:0,p:0}]},branches=[],doublings=[];
for(let d=1;d<=3125;d++){let P=parent.out.length,r=traceLift(parent);parent=r.sink;if(parent.out.length!==P)doublings.push([d,parent.out.length]);if(r.cand.length>1){let log={d,keep:r.keep,adj:r.adj,counts:r.cand.map(c=>c.trace.reduce((v,r)=>(v[r.c]=(v[r.c]||0)+1,v),{})),words:r.cand.map(c=>[...c.out].join(""))};branches.push(log);console.log(log)}}
if(JSON.stringify(branches.map(x=>x.d))!=="[1,8,651,1953,2077,3125]")throw Error("branch check failed");
let out=parent.out;
function uniqueLift(out){let R=[0,1,2,3];for(let b of out)for(let i=0;i<4;i++)R[i]=G[4*b+R[i]];let cyc=cycles(R);if(cyc.length!==1)throw Error("branch before compression");let u=Math.min(...cyc[0]),child=new Uint8Array(out.length*cyc[0].length);for(let j=0;j<child.length;j++){u=G[4*out[j%out.length]+u];child[j]=u>>1}return child}
for(let d=3126;d<=5501;d++){let P=out.length;out=uniqueLift(out);if(out.length!==P)doublings.push([d,out.length])}
if([...out].join("")!=="000010010000010001011100010000010010100010100010111100100111100110000010100111100100010100010100")throw Error("word5501");
const CH=65536,maps=new Uint8Array(CH),outs=new Uint16Array(CH*4),comp=new Uint8Array(65536),rep=new Uint8Array(256),len=new Uint8Array(256),num=new Uint8Array(256);
for(let w=0;w<CH;w++){let m=0;for(let s=0;s<4;s++){let u=s,z=0;for(let i=0;i<16;i++){u=G[4*(w>>i&1)+u];z|=(u>>1)<<i}outs[4*w+s]=z;m|=u<<(2*s)}maps[w]=m}
for(let a=0;a<256;a++)for(let b=0;b<256;b++){let v=0;for(let s=0;s<4;s++)v|=(a>>(2*(b>>(2*s)&3))&3)<<(2*s);comp[256*a+b]=v}
for(let a=0;a<256;a++){let q=cycles([0,1,2,3].map(x=>a>>(2*x)&3));num[a]=q.length;rep[a]=Math.min(...q[0]);len[a]=q[0].length}
let chunks=new Uint16Array(out.length/16),next=new Uint16Array(chunks.length);for(let j=0;j<out.length;j++)chunks[j>>4]|=out[j]<<(j&15);
let end=Number(process.argv[2]||20000000);
for(let d=5502;d<=end;d++){let ret=228;for(let j=0;j<chunks.length;j++)ret=comp[256*maps[chunks[j]]+ret];if(num[ret]>1)throw Error("new candidate branching "+d);let u=rep[ret];if(len[ret]>1){next=new Uint16Array(chunks.length*len[ret]);doublings.push([d,16*next.length])}for(let j=0;j<next.length;j++){let w=chunks[j%chunks.length];next[j]=outs[4*w+u];u=maps[w]>>(2*u)&3}let tmp=chunks;chunks=next;next=tmp.length===chunks.length?tmp:new Uint16Array(chunks.length)}
console.log({end,doublings,period:16*chunks.length,word:[...chunks]});
if(end===20000000&&JSON.stringify([...chunks])!=="[2762,14745,9215,13442,35569,29912,6547,51108,32375,19453,22543,54107]")throw Error("final word mismatch");
