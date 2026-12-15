function count(C,M,r,U,d=C.length){
  let a=((r-1)%M+M)%M+1;
  let A=a>U?[]:[[a,a+Math.floor((U-a)/M)*M,1n]];
  let peak=0;
  for(let i=0;i<d;i++){
    const c=C[i],E=new Map();let hit=0n;
    const add=(x,w)=>{const s=x%M;if(!E.has(s))E.set(s,new Map());const t=E.get(s);t.set(x,(t.get(x)??0n)+w);};
    const put=(lo,hi,w)=>{if(lo<=hi){add(lo,w);add(hi+M,-w);}};
    for(const [l,h,w] of A){
      if(l<=c&&c<=h&&(c-l)%M===0)hit+=w;
      if(l<c){const z=l+M*Math.floor((Math.min(h,c-1)-l)/M);put(c-z,c-l,w);}
      if(h>c){const z=h-M*Math.floor((h-Math.max(l,c+1))/M);put(z-c,h-c,w);}
    }
    if(i===d-1)return {hit,peak};
    A=[];
    for(const t of E.values()){let w=0n,h=0;for(const x of [...t.keys()].sort((a,b)=>a-b)){const v=t.get(x);if(v===0n)continue;if(w!==0n)A.push([h,x-M,w]);w+=v;h=x;}}
    peak=Math.max(peak,A.length);
    if(A.length>2+2*M*(i+1))throw Error('bound');
  }
}
let s=50;const R=n=>(s=(Math.imul(s,1664525)+1013904223)>>>0)%n;
let peak=0;
for(let t=0;t<8000;t++){let C=Array.from({length:1+R(14)},()=>R(100));let M=1+R(t%3===0?193:18),r=R(M),U=R(C.reduce((a,b)=>a+b,0)+1),d=1+R(C.length);let B=0n;
for(let x=1;x<=U;x++)if(x%M===r){let y=x;for(let i=0;i<d;i++){y=Math.abs(y-C[i]);if(!y){if(i===d-1)B++;break;}}}
let z=count(C,M,r,U,d);if(z.hit!==B)throw Error(JSON.stringify({C,M,r,U,d}));peak=Math.max(peak,z.peak);}
console.log({cases:8000,peak});
