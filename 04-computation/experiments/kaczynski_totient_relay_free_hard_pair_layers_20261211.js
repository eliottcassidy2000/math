function audit(term, lim, abs=[3,7,43,1033,13,19]) {
 const items=[...abs,...term], n=abs.length;
 const M=Array.from({length:5},(_,j)=>[j,Array.from({length:1<<j},(_,i)=>2*i)]);
 const cap=abs.map(()=>1), rows=[];let G=0;
 for(const p of items){let r=p-1,g=0;while(r%2===0){r/=2;g++;}const d=abs.map(q=>{let v=0;while(r%q===0){r/=q;v++}return v});if(r!==1)throw Error("bad support "+p);d.forEach((v,i)=>cap[i]+=v);rows.push([g,d]);G+=g;}
 if(lim>=0)cap[0]=lim;
 const stride=[];let N=1;for(const q of cap){stride.push(N);N*=q+1;}if(N>1e6) throw Error('unexpected profile count');
 const a=Array.from({length:G+1},()=>new Int32Array(N));
 for(let f=0;f<2**items.length;f++){
   const d=abs.map(()=>0);let g=0;for(let j=0;j<items.length;j++)if(f>>j&1){g+=rows[j][0];rows[j][1].forEach((v,i)=>d[i]+=v);}
   if(lim>=0&&d[0]>lim)continue;
   const loc=d.reduce((s,v,j)=>s+v*stride[j],0), out=a[g];
   function write(j,i,sg){if(j===n){out[i]+=sg;return;}write(j+1,i,sg);if(!(f>>j&1)&&d[j]<cap[j])write(j+1,i+stride[j],-sg);}
   write(0,loc,1);
 }
 for(const v of a)for(let j=0;j<n;j++){const s=stride[j],b=s*(cap[j]+1);for(let t=0;t<N;t+=b)for(let i=t+s;i<t+b;i++)v[i]+=v[i-s];}
 let bad=0;const v=new Int32Array(G+32);
 for(let i=0;i<N;i++){
   let js=[]; for(const [j,Q] of M){v.fill(0);for(let h=0;h<=G;h++)if(a[h][i])for(const t of Q)v[h+t]+=a[h][i];
     let sm=0,hi=0;for(let g=0;g<v.length;g++){sm+=v[g];const z=sm+v[g];if(z*((2<<j)+1)<hi*(2<<j)){js.push(j);break;}if(z>hi)hi=z;}
   }
   if(js.length)bad++;
 }
 return [bad,N];}


const A=[3,7,43,1033,13,19], core=[37,109,229,883,127];
const tests=[
 [core.concat(79),-1,A,[0,6156]],
 [core.concat(6637),-1,A.concat(79),[0,22680]],
 [core.concat(3623803),-1,A.concat(79,6637),[0,108864]],
 [core.concat(157,313),-1,A.concat(79,6637),[0,83160]],
 [core,3,A,[0,864]],
 [core,4,A,[7,1080]]
];
function prime(p){for(let d=2;d*d<=p;d++)if(p%d===0)return false;return true;}
for (const [t,h,a,z] of tests) {
 if(!a.concat(t).every(prime))throw Error("invalid prime");
 const w=audit(t,h,a);
 if(String(w)!==String(z))throw Error(JSON.stringify([t,h,a,w,z]));
 console.log({t,h,a,w});
}
