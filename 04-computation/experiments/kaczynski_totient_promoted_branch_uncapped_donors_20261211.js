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


const A=[3,7,43,1033,13,19,14197], C=[37,109,229,547,3613,883];
const R=[7155289,46509373], Q=[163,487,379,264192517,20899,47629,95257];
function prime(p){for(let d=2;d*d<=p;d++)if(p%d===0)return false;return true;}
function valuation(n){let e=0;while(n%3===0){e++;n/=3;}return e;}
if(!R.concat(Q).every(prime)||String(Q.map(p=>valuation(p-1)))!=="4,5,3,6,5,5,5")throw Error("donor arithmetic");
const result=[];
for(const p of R){
 const base=audit(C.concat(p),9,A);if(base[0]!==0)throw Error("cap-nine baseline");const row=[p,base[1]];
 for(const q of Q){const r=audit(C.concat(p,q),-1,A);if(r[0]!==0)throw Error("uncapped row");row.push(r[1]);}result.push(row);
}
if(String(result.flat())!=="7155289,32400,81000,84240,86400,160380,105300,102960,102960,46509373,38880,97200,101088,103680,192456,126360,123552,123552")throw Error("row census");
console.log(result);
