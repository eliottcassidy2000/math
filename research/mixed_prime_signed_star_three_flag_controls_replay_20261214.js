const one=()=>new Set([0]),top=a=>a.size?Math.max(...a):-Infinity,bottom=a=>a.size?Math.min(...a):Infinity;
const xor=(...sets)=>{const t=new Set;for(const s of sets)for(const x of s)if(t.has(x))t.delete(x);else t.add(x);return t;};
const shift=(a,k)=>new Set([...a].map(i=>i+k)),ref=a=>new Set([...a].map(i=>-i));
const mul=(a,b)=>xor(...[...a].map(k=>shift(b,k)));
const equal=(a,b)=>a.size===b.size&&[...a].every(x=>b.has(x));
function div(a,b){if(!b.size)throw Error('zero divisor');const q=new Set();let f=a,lo=bottom(a)-bottom(b);while(f.size){let j=top(f)-top(b);if(j<lo)throw Error('not exact');q.add(j);f=xor(f,shift(b,j));}return q;}
function G(J){let q=new Set,p=one();for(let w of J){q=xor(q,p);p=xor(p,shift(p,w));}return xor(q,one());}
function histogram(A,B){const h=mul(G(B),ref(G(A)));
 // Only second differences are used. Integrate to one representative of that affine flag class.
 if(!h.size)return h;
 let f=new Map();for(let c=bottom(h)-1;c<=top(h);c++)f.set(c+1,(+h.has(c))^(f.get(c-1)||0));
 let out=new Set();for(let c=bottom(h);c<=top(h);c++)if((f.get(c+1)||0)^(f.get(c-1)||0))out.add(c);
 return out;
}
function unsigned(g){let f=xor(g,one()),p=[];while(!equal(f,one())){
 let d=top(f),e=top(xor(f,new Set([d]))),r=e===-Infinity?d:d-e;
 if(r<=0)throw Error('degree');p.push(r);f=div(xor(f,one()),new Set([0,r]));
 }return p;}
function ratio(num,den,S){if(equal(num,den)){if(S!==0)throw Error('empty');return [];}
 let got=[];while(num.size){let p=top(den)-top(num);if(p<=0)throw Error('unbounded');got.push(p);num=xor(num,shift(num,p),den);}
 got.push(S-got.reduce((a,b)=>a+b,0));return got.reverse();
}
function decode(hp,hm,ht){
 if(!ht.size){
  if(!hp.size&&hm.size)return [[],unsigned(hm)];
  if(!hm.size&&hp.size)return [unsigned(ref(hp)),[]];
  throw Error('empty ambiguity');
 }
 const h=div(mul(hp,hm),ht),z=xor(h,hp,hm,ht);
 return [ratio(ref(xor(h,hm)),ref(z),-bottom(z)),ratio(xor(h,hp),z,top(z))];
}
const P=[2,3,5,7,11,13,17];let trials=0,hasSingleton=0,empty=0;
for(let m=0;m<3**P.length;m++){
 let A=[],B=[],n=m;for(let w of P){let b=n%3;n=Math.floor(n/3);if(b===1)A.push(w);if(b===2)B.push(w);}
 if(A.length+B.length<2)continue;
 const a=[...A,19],b=[...B,23],out=decode(histogram(a,B),histogram(A,b),histogram(a,b));
 if(JSON.stringify(out)!==JSON.stringify([A,B]))throw Error([A,B,out]);
 trials++;hasSingleton+=+(A.length===1||B.length===1);empty+=+(A.length===0||B.length===0);
}
console.log({trials,hasSingleton,empty});
