/* ---- multi-hazard: impact -> fire in the impact zone -> cooling, cascading rupture/buckling (port of src/multihazard.py) ---- */
const MH={EPSY:355/210000,RU:470/355,TH:[20,100,200,300,400,500,600,700,800],KY:[1,1,1,1,1,.78,.47,.23,.11],KE:[1,1,.9,.8,.7,.6,.31,.13,.09]};
function interp(x,xs,ys){if(x<=xs[0])return ys[0];for(let i=1;i<xs.length;i++)if(x<=xs[i])return ys[i-1]+(ys[i]-ys[i-1])*(x-xs[i-1])/(xs[i]-xs[i-1]);return ys[ys.length-1]}
const mhKy=t=>interp(t,MH.TH,MH.KY),mhKE=t=>interp(t,MH.TH,MH.KE);
function mhChi(t){const a=0.65*Math.sqrt(235/355),lt=0.5*Math.sqrt(mhKy(t)/mhKE(t)),ph=0.5*(1+a*lt+lt*lt);return 1/(ph+Math.sqrt(ph*ph-lt*lt))}
const MHKC={T:[20.0, 100.0, 150.0, 200.0, 250.0, 300.0, 350.0, 400.0, 450.0, 500.0, 550.0, 600.0, 650.0, 700.0, 800.0],V:[1.0, 1.0, 0.9144, 0.8343, 0.7623, 0.7027, 0.6564, 0.6226, 0.5596, 0.4969, 0.3916, 0.2872, 0.2119, 0.1367, 0.0699]};   // buckling resistance of the OpenSees member, relative to 20 C (v9)
const mhKc=t=>interp(t,MHKC.T,MHKC.V);
const mhRu=t=>interp(t,[20,300,400,1200],[MH.RU,MH.RU,1,1]);
const mhEth=t=>t>20?(1.2e-5*t+0.4e-8*t*t-2.416e-4)/MH.EPSY:0;
function mhSolve(T,k,delta,lam){ // k = EA/L per member; returns forces, displacements, load part fL, factor
  const nf=T.free.length,map=new Int32Array(2*T.N).fill(-1);T.free.forEach((d,i)=>map[d]=i);const K=new Float64Array(nf*nf);
  T.el.forEach(([i,j],e)=>{const [cx,cy]=T.c[e],B=[-cx,-cy,cx,cy],idx=[2*i,2*i+1,2*j,2*j+1];
    for(let a=0;a<4;a++){const ia=map[idx[a]];if(ia<0)continue;for(let b=0;b<4;b++){const ib=map[idx[b]];if(ib<0)continue;K[ia*nf+ib]+=k[e]*B[a]*B[b]}}});
  const LU=luFactor(K,nf);
  const solveRhs=(load,dl)=>{const b=new Float64Array(nf);if(load)T.free.forEach((d,i)=>b[i]=load*T.F[d]);
    if(dl)T.el.forEach(([i,j],e)=>{if(!dl[e])return;const [cx,cy]=T.c[e],q=k[e]*dl[e],add=(d,v)=>{const m=map[d];if(m>=0)b[m]+=v};add(2*i,-q*cx);add(2*i+1,-q*cy);add(2*j,q*cx);add(2*j+1,q*cy)});
    const u=luSolve(LU,b),f=new Float64Array(T.M);const g=d=>map[d]<0?0:u[map[d]];
    T.el.forEach(([i,j],e)=>{const [cx,cy]=T.c[e];f[e]=k[e]*(-cx*g(2*i)-cy*g(2*i+1)+cx*g(2*j)+cy*g(2*j+1))-(dl?k[e]*dl[e]:0)});return {u,f}};
  const r=solveRhs(lam==null?1:lam,delta),fL=solveRhs(1,null).f;let umax=0;for(const v of r.u)umax=Math.max(umax,Math.abs(v));
  return {f:r.f,umax,fL,solveRhs}}
function mhSens(T,st){const M=T.M,S=new Float64Array(M*M);for(let k=0;k<M;k++){const d=new Float64Array(M);d[k]=1;const f=st.solveRhs(0,d).f;for(let j=0;j<M;j++)S[j*M+k]=f[j]}return S}
function mhZone(T,e0){const m=e=>{const [i,j]=T.el[e];return [(T.X[i][0]+T.X[j][0])/2,(T.X[i][1]+T.X[j][1])/2]};const c=m(e0),z=[];
  for(let e=0;e<T.M;e++){if(e===e0)continue;const p=m(e);if(Math.hypot(p[0]-c[0],p[1]-c[1])<=1.5+1e-9)z.push(e)}return z}
function mhSimulate(T,A,D,e0,thmax,h,p,o={}){ // h: -1 = no control, 0,1,2 hops, 99 = centralised
  const M=T.M,win=o.win||120,nfire=8,gain=0.2,target=0.95,alive=new Uint8Array(M).fill(1);alive[e0]=0;const temp=new Float64Array(M).fill(20),dc=new Float64Array(M),zone=mhZone(T,e0),fail=[],trace=[],log=[];let collapse=false;
  const u0=mhSolve(T,Float64Array.from(A,(a,e)=>a/T.L[e]),null).umax;
  function state(res=1e-3){const k=new Float64Array(M),fat=new Float64Array(M),fac=new Float64Array(M),dt=new Float64Array(M);
    for(let e=0;e<M;e++){k[e]=A[e]*mhKE(temp[e])/T.L[e]*(alive[e]?1:res);fat[e]=A[e]*mhKy(temp[e]);fac[e]=A[e]*mhKc(temp[e]);dt[e]=dc[e]+(temp[e]>20?mhEth(temp[e])*T.L[e]:0)}
    const s=mhSolve(T,k,dt);const r=new Float64Array(M);for(let e=0;e<M;e++)r[e]=alive[e]?Math.abs(s.f[e])/(s.f[e]>=0?fat[e]:fac[e]):0;return Object.assign(s,{fat,fac,r,dt})}
  const peak=r=>{let m=0;for(const v of r)m=Math.max(m,v);return m};
  function cascade(){while(true){const s=state();if(s.umax>100*u0||fail.length>0.15*M||(fail.length>0&&state(1e-8).umax>100*u0)){collapse=true;return}
    let j=-1,x=1;for(let e=0;e<M;e++){if(!alive[e])continue;const v=s.r[e]/(s.f[e]>=0?mhRu(temp[e]):1);if(v>x){x=v;j=e}}if(j<0)return;alive[j]=0;fail.push(j)}}
  function control(steps){if(collapse)return;const s=state();if(h<0){for(let i=0;i<steps/10;i++)trace.push(peak(s.r));return}
    const S=mhSens(T,s),f0=s.f,d0=Float64Array.from(dc),den=new Float64Array(M),lj=[],lw=[];
    for(let k=0;k<M;k++){const js=[],ws=[];for(let j=0;j<M;j++)if(h>=99||D[k][j]<=h){const v=S[j*M+k];if(v!==0){js.push(j);ws.push(v);const fa=f0[j]>=0?s.fat[j]:s.fac[j];den[k]+=(v/fa)**2}}lj.push(js);lw.push(ws);den[k]+=1e-12}
    const ff=new Float64Array(M),ov=new Float64Array(M),sg=new Float64Array(M),fa=new Float64Array(M);
    for(let t=0;t<steps;t++){for(let j=0;j<M;j++){let v=f0[j];for(let k=0;k<M;k++){const dd=dc[k]-d0[k];if(dd!==0)v+=S[j*M+k]*dd}ff[j]=v;fa[j]=v>=0?s.fat[j]:s.fac[j]}
      let om=0,pk=0;for(let j=0;j<M;j++){const rr=alive[j]?Math.abs(ff[j])/fa[j]:0;pk=Math.max(pk,rr);ov[j]=alive[j]?Math.max(0,rr-target):0;om=Math.max(om,ov[j]);sg[j]=Math.sign(ff[j])/fa[j]}
      if(t%10===0)trace.push(pk);
      if(p>2&&om>0)for(let j=0;j<M;j++)ov[j]=ov[j]*Math.pow(ov[j]/om,p-2);
      for(let k=0;k<M;k++){if(!alive[k]){dc[k]=0;continue}let g=0;const js=lj[k],ws=lw[k];for(let q=0;q<js.length;q++){const j=js[q];if(ov[j])g+=ov[j]*sg[j]*ws[q]}
        const dm=5*T.L[k];dc[k]=Math.max(-dm,Math.min(dm,dc[k]-gain*g/den[k]))}}}
  const rec=st=>{const s=state();log.push({stage:st,peak:peak(s.r),failed:fail.length,collapse})};
  rec("impact");control(3*win);cascade();rec("after impact");
  const tmax=[];for(let i=1;i<=nfire;i++)tmax.push(20+(thmax-20)*i/nfire);
  for(const th of tmax){if(collapse)break;zone.forEach(e=>temp[e]=th);control(win);cascade()}rec("fire");
  for(let i=nfire-1;i>=0;i--){if(collapse)break;const th=i===0?20:20+(thmax-20)*i/nfire;zone.forEach(e=>temp[e]=th);control(win);cascade()}rec("cooled");
  const out={collapse,failed:fail,zone,trace,log};
  if(!collapse){const s=state();let lam=Infinity;const fS=s.f.map((v,e)=>v-s.fL[e]);
    for(let e=0;e<M;e++){if(!alive[e]||Math.abs(s.fL[e])<1e-12)continue;const a=s.fL[e],b=fS[e],c=A[e];lam=Math.min(lam,Math.max((c-b)/a,(-c-b)/a))}
    out.lam=lam;out.final=peak(s.r);out.r=s.r;out.f=s.f}
  return out}
