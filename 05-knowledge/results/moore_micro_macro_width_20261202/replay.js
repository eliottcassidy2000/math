const ok=(v)=>{if(!v)throw Error("replay failed");};
for(const [d,r,t] of [[3,1,-2],[7,2,-3],[57,7,-8]]){
 const n=d*d+1,alpha=Math.floor(-t*n/(d-t)),non=d*(d-1);
 ok(r*r+r===d-1&&t*t+t===d-1);
 const mr=(-d-t*(n-1))/(r-t),mt=n-1-mr;ok(Number.isInteger(mr)&&Number.isInteger(mt));
 for(let s=1;s<=alpha;s++)if(s-Math.floor(d*s/(n-s))<=d&&d>=7)ok(s<=d+1);
 let k=d===57?9:3,low=Math.ceil(non/k)+1,rows=[];
 for(let s=low;s<=alpha;s++)rows.push([s-d,s-Math.floor(d*s/(n-s))]);
 if(d===57){ok(low===356&&alpha===400);ok(Math.min(...rows.map(x=>x[0]))===299);ok(Math.min(...rows.map(x=>x[1]))===349);}
 if(d===7){ok(low===15&&alpha===15&&rows[0][1]===12);}
 console.log({d,n,r,t,alpha,mr,mt,marked:1+2*n*(d+1)});
}
console.log({degree57MinimumOrdinaryDigits:(5n**1083n).toString().length});