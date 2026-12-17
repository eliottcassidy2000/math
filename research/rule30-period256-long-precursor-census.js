/* Shannon's full-prefix phase quotient for the P=128 gate; exact
 * P=256 continuation enumeration for terminal prefixes of length >=2000.
 * No tail cap is used. Local moving-edge row evolution checks each maximum.
 */
function exact(P) {
 const n=BigInt(P), mask=(1n<<n)-1n, a=mask/3n, path=[];
 let TT=[];let count=0, depth=-1, ties=0, terminal=0, witness="", per={};
 function walk(a,b,p,d) {
   ++count; per[p]=(per[p]??0)+1;
   if(d>depth){depth=d;ties=0;witness=path.slice(0,d).join("");}
   if(d===depth)++ties;
   let f=a|b;
   for(let s=1n;s<n;s<<=1n) f^=f<<s;
   f&=mask;
   if(f>>(n-1n)){++terminal;if(d>=2000)TT.push(path.slice(0,d).join(''));return;}
   const c=(f<<1n)&mask;
   const doubles=p<n&&((c^(c>>p))&(mask>>p))!==0n;
   path[d]=0;walk(b,c,doubles?2n*p:p,d+1);
   if(!doubles){path[d]=1;walk(b,c^mask,p,d+1);}
 }
 walk(a,a,2n,0);
 return TT;
}

function ruleTail(prefix,cap=2500000){
 const N=256n,M=(1n<<N)-1n;let a=M/3n,b=a;
 function ext(a,b){let f=a|b;for(let k=1n;k<N;k<<=1n)f^=f<<k;f&=M;return f>>(N-1n)?null:(f<<1n)&M;}
 for(const bit of prefix+"0"){const c=ext(a,b);if(c===null)throw Error("prefix");a=b;b=bit==="0"?c:c^M;}
 const stack=[{a,b,stage:0,c:null,flip:0}],path=[],hist={};
 let best=0,tie=0,w="",vis=0,ends=0,rng=823464;
 while(stack.length&&vis<cap){
  const d=stack.length-1,obj=stack[d];
  if(obj.stage===0){
   vis++;if(d>best){best=d;w=path.slice(0,d).join("");tie=0;}if(d===best)tie++;
   obj.c=ext(obj.a,obj.b);if(obj.c===null){ends++;stack.pop();continue;}
   rng^=rng<<13;rng^=rng>>>17;rng^=rng<<5;obj.flip=rng&1;obj.stage=1;path[d]=obj.flip;
   stack.push({a:obj.b,b:obj.flip?obj.c^M:obj.c,stage:0,c:null,flip:0});
  }else if(obj.stage===1){obj.stage=2;path[d]=obj.flip^1;stack.push({a:obj.b,b:obj.flip?obj.c:obj.c^M,stage:0,c:null,flip:0});}
  else stack.pop();
 }
 const full="111"+prefix+"0"+w+"0";
 let u=Uint8Array.from(full,Number),v=u.slice(),found={};
 for(let t=1;t<=512;t++){for(let j=u.length-1;j>=1;j--)u[j]^=u[j-1]|(j>=2?u[j-2]:0);if([128,256,512].includes(t))found[t]=u.findIndex((x,j)=>x!==v[j]);}
 return {best,total:prefix.length+1+best,vis,ends,tie,remaining:stack.length,word:w,direct:found};
}
const inputs=exact(128), hits=inputs.map(w=>({p:w,r:ruleTail(w,Infinity)}));
const best=Math.max(...hits.map(x=>x.r.total)), weight=hits.reduce((a,b)=>a+b.r.vis,0), opts=hits.filter(x=>x.r.total===best);
if(inputs.length!==423||best!==4482||weight!==3031205||opts.length!==1||opts[0].p.length!==2001||opts[0].r.tie!==2)throw Error("band census");
console.log({starts:inputs.length,nodes:weight,best,firstPlateau:opts[0].p.length,tail:opts[0].r.best,optima:opts[0].r.tie});
