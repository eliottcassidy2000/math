function solve(parts,s,e){
 const color=parts.flatMap((d,i)=>Array(d).fill(i)),N=color.length,P=[];
 for(let a=0;a<N;a++)for(let b=a+1;b<N;b++)if(color[a]!==color[b])P.push((1<<a)|(1<<b));
 const pop=n=>{let k=0;for(;n;n&=n-1)k++;return k;};
 const sets=d=>Array.from({length:1<<N},(_,i)=>i).filter(i=>pop(i)===d);
 const filt=d=>P.map(m=>sets(d).reduce((v,q,i)=>v|((q&m)?1<<i:0),0));
 const f=filt(s),g=filt(e),D=new Map(),first=[];
 const rec=(u,v,w)=>{
  if(!u||!v||!w)return 0;const k=[Math.min(u,v),Math.max(u,v),w].join('/');
  if(D.has(k))return D.get(k);
  let best=99;
  for(let q=0;q<P.length;q++){
   const a=u&f[q],b=v&f[q],c=w&g[q];
   if(a===u||b===v||c===w&&e>0)continue;
   const z=Math.max(a?rec(a,v,w):0,b?rec(u,b,w):0,c?rec(u,v,c):0);
   if(z+1<best)best=z+1;
  }
  D.set(k,best);return best;
 };
 // A branch with unchanged hypotheses but a consumed query might still be safe if one of the other
 // branches makes progress; skipping such a query is harmless, since on the unchanged branch it yields nothing.
 const got=rec((1<<sets(s).length)-1,(1<<sets(s).length)-1,(1<<sets(e).length)-1);
 const L=2*s+e+1,a=N-L,q=Math.floor(N/a),r=N%a,C=t=>t*(t-1)/2;
 const fixed=a<Math.max(...parts)?99:(a-r)*C(q)+r*C(q+1);
 return {parts,s,e,got,fixed,m:D.size};
}
let outputs=[];for(let n=3;n<=6;n++)for(let s=0;s<=2;s++)for(let e=0;e<=2;e++)if(s+e>0&&2*s+e+1<=n-1)outputs.push(solve(Array(n).fill(1),s,e));
const want=[3,2,6,5,2,4,4,7,2,3,3,6,10,10];
if(outputs.map(o=>o.got).join()!==want.join()||outputs[7].m!==1711)throw Error("adaptive table");
console.log(outputs);
