"use strict";
function audit(H,W=15,max=256){
 function gcd(a,b){while(b){const x=a%b;a=b;b=x;}return a;}
 const unit=a=>gcd(a,W)===1;
 const k0=4;
 let states=new Map();
 for(let a=0;a<W;a++)if(unit(a)){
 const b=(a+2*(H+1))%W;if(!unit(b))continue;const row=[];
 function f(pos){
  if(row.length===k0){
   let z=row.slice(),x=H,seen=[];
   for(let t=0;t<k0;t++){if(z[0]&1)seen.push(t);x=Math.abs(x-z[0]);z=z.slice(1).map((v,i)=>Math.abs(v-z[i]));}
   if(x<2)return;
   const key=(x-2)+"/"+seen.join(",");
   let prev=states.get(key);if(!prev)states.set(key,prev={seen,remain:x-2,loc:new Set(),path:new Map()});prev.loc.add(pos);if(!prev.path.has(pos))prev.path.set(pos,[a,...row]);return;
  }
  for(let w=0;w<=3;w++){const q=(pos+2*(w+1))%W;if(unit(q)){row.push(w);f(q);row.pop();}}
 }
 f(b);
 }
 let records=[[k0,states.size]], last=null;
 for(let t=k0;t<max;t++){
   const next=new Map();
   for(const st of states.values()){
    let p=0;for(let j of st.seen)if((j&t)===j)p^=1;
    for(let bit=0;bit<=Math.min(st.remain,1);bit++){
     let s=bit?st.seen.concat(t):st.seen,r=st.remain-bit,key=r+"/"+s.join(",");
     for(let q of st.loc)for(const w of [(bit^p),(bit^p)+2]){
      const pos=(q+2*(w+1))%W;if(!unit(pos))continue;
      let item=next.get(key);if(!item)next.set(key,item={seen:s,remain:r,loc:new Set(),path:new Map()});item.loc.add(pos);if(!item.path.has(pos))item.path.set(pos,st.path.get(q).concat(w));
     }
    }
   }
   if(!next.size){let z=states.values().next().value;last=z?.path.values().next().value??null;}
   states=next;
   if(t<24||t%50===0||!states.size)records.push([t+1,states.size]);
   if(!states.size||states.size>400000)break;
 }
 return {records,last};
}
function actual(X,Hs){
 const s=new Uint8Array((X>>1)+1),p=[];for(let x=3;x*x<=X;x+=2)if(!s[x>>1])for(let j=x*x;j<=X;j+=2*x)s[j>>1]=1;for(let x=3;x<=X;x+=2)if(!s[x>>1])p.push(x);
 const gap=Uint8Array.from(p.slice(1),(x,i)=>(x-p[i])/2-1), rec=new Map();
 for(let i=0;i<gap.length;i++)if(Hs.includes(gap[i])){
 let j=i+1;while(j<gap.length&&gap[j]<=3)j++;
 let b=Array.from(gap.subarray(i,j)),d=0;const h=gap[i];while(b.length){const prev=rec.get(h);if(b[0]>1&&(!prev||d>prev.d))rec.set(h,{X,d,H:h,v:b[0],start:p[i],primes:p.slice(i,i+d+2),word:Array.from(gap.subarray(i,i+d+1))});b=b.slice(1).map((v,k)=>Math.abs(v-b[k]));d++;}
 }
 return [...rec.values()];
}
function direct(raw){let a=raw.slice();for(let d=a.length-1;d;d--)for(let i=0;i<d;i++)a[i]=Math.abs(a[i]-a[i+1]);return a[0];}
function gcd(a,b){while(b){let c=a%b;a=b;b=c;}return a;}
function check(H, W, cutoff){
 const {records,last}=audit(H,W,70);
 if(records.at(-1).join()!==cutoff+",0")throw Error("cutoff");
 let p=last[0],raw=[H,...last.slice(1)];
 if(raw.length!==cutoff||gcd(p,W)!==1||direct(raw)<2)throw Error("sharpness");
 for(const x of raw){p+=2*(x+1);if(gcd(p,W)!==1)throw Error("witness wheel");}
 return [H,W,cutoff,last,direct(raw)];
}
const expected=[[4,16,16,16],[5,27,23,23],[6,35,24,23],[7,38,32,28],[8,39,34,28],[9,38,36,26],[10,41,38,34],[11,44,41,38],[12,41,39,37]];
const table=expected.flatMap(([H,a,b,c])=>[check(H,105,a),check(H,1155,b),check(H,15015,c)]);
const found=actual(20000000,[4,5,6,7,8,9]).sort((x,y)=>x.H-y.H);
if(found.map(x=>[x.H,x.d,x.start].join(":")).join()!=="4:7:348421,5:8:3058859,6:9:14699,7:8:14019601,8:10:5703263,9:8:1652843")throw Error("actual sample");
console.log({table,found});
