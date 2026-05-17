*######################################################################################################################*
*###                                                                                                                ###*
*###                                                                                                                ###*
*######################################################################################################################*
*                                         -Addressing Data From Exel File-                                             *
*######################################################################################################################*
$eolcom ->
$onecho > SimData.txt
Par=HourlyData Rng=HData!A1:P49 Cdim=1 Rdim=1
Par=NodeData Rng=NData!A1:C5 Cdim=1 Rdim=1
$offecho
*######################################################################################################################*
*                                          -Exchange Data With Exel File-                                              *
*######################################################################################################################*
Sets
t Time index /1*48/
i Components /i01*i04/
st(i) STPV /i01/
wi(i) Wind /i02/
b(i)  BESS  /i03/
h(i)  HVAC  /i04/
k  /k01*k05/
;
Parameters
HourlyData(t,*)
NodeData(i,*);
$call gdxxrw SimData.xlsx log=gdxxrw.log trace=3 squeeze='N' @SimData.txt
$gdxin SimData.gdx
$load HourlyData,NodeData
$gdxin
*######################################################################################################################*
*                                       -Inputs Scalars,Parameters,Variables-                                          *
*######################################################################################################################*
Display HourlyData,NodeData;


Scalars
tau,Com_WT,Com_PV,Pr0,eta_ch,eta_dch,C_deg,phi,A_Glass, R,glass_thic,Tav,M_air,C_air
a1,a2,a3,a4;
Parameters
Qh_LD(t),C_buy(t),C_Sell(t),Pmax_ch,Pmax_dch,Pmin_ch,Pmin_dch,E0_B,E_cap,SoCmax_B
SoCmin_B,U,L,Ph_LD(t),Load_Up(t),Load_Down(t),Wind_Up(t)
Wind_Down(t),PV_Up(t),PV_Down(t),irr(t);
Variables
F,C_grid,P_B(b,t),Cdeg_BESS(b,t),P(t);
Positive Variables
C_WT,C_PV,C_BESS,Ph_LDp(t),Qh_LDp(t),P_sur(t),P_def(t),C_rev,P_ch(b,t),P_dch(b,t),E_B(b,t),E_cum(b,t),E0_cum(b,t)
SoCup_B(b,t),SoClow_B(b,t),Ph_WT(wi,t),Ph_PV(st,t),tmp_in(t);
Binary Variables
beta_ch(b,t),beta_dch(b,t),bb(b,t),b_ch(b,t),b_dch(b,t),I_def(t),I_sur(t),delta(k,t);
*######################################################################################################################*
*                                                 -Initial Calculation-                                                *
*######################################################################################################################*
*Scalars
A_Glass=0.01143*100;
R=1.2;
glass_thic=3.2;
Tav=0.508;
M_air=82.9;
C_air=1005*0.0001;
a1=0.85*( 1-( 1/(M_air*C_air*R) ) );
a2=3* 1/(M_air*C_air*R);
a3=4* (A_Glass*Tav)/(M_air*C_air*R);
a4=1.2* 1/(M_air*C_air);
tau=1;
phi=0.2;
Com_WT=8;
Com_PV=4;
Pr0=221.9/10;
eta_ch=0.95;
eta_dch=0.95;
C_deg=0.3*10;
*Parameters*
C_buy(t)=HourlyData(t,'Price')/10;
C_Sell(t)=0.8*C_buy(t);
Pmax_ch=0.9;
Pmax_dch=0.9;
Pmin_ch=0.1;
Pmin_dch=0.1;
E_cap=1;
E0_B=0.5*E_cap;
SoCmax_B=0.9;
SoCmin_B=0.1;
U=E_cap*SoCmax_B;
L=0;
irr(t)=HourlyData(t,'PV')*1000;
Load_Up(t)=HourlyData(t,'Load_Up');
Load_Down(t)=HourlyData(t,'Load_Down');
Wind_Up(t)=HourlyData(t,'WT_Up')*0.5;
Wind_Down(t)=HourlyData(t,'WT_Down')*0.5;
PV_Up(t)=HourlyData(t,'PV_Up');
PV_Down(t)=HourlyData(t,'PV_Down');
Parameter Ac_co(k) /k01 0.2, k02 0.4, k03 0.6, k04 0.8, k05 1/;
*Variables*
SoClow_B.lo(b,t)=0.1;
SoCup_B.up(b,t)=0.9;
P.lo(t)=-2.5;
P.up(t)=2.5;
Display Load_Up,Wind_Up,PV_Up,irr,a1,a2,a3,a4,Ac_co;

*######################################################################################################################*
*                                                      -Equations-                                                     *
*######################################################################################################################*
Equations
Equation01,Equation02,Equation03,Equation04,Equation05,Equation06,Equation07,Equation08,Equation09,Equation10,Equation11
Equation12,Equation13,Equation14,Equation15,Equation16,Equation17,Equation18,Equation19,Equation20,Equation21,Equation22
Equation23,Equation24,Equation25,Equation26,Equation27,Equation28,Equation29,Equation30,Equation31,Equation32,Equation33
Equation34,Equation35,Equation36,Equation37,Equation38,Equation39,Equation40,Equation41
;
*--------------------------------------------------Objective Functions*------------------------------------------------*
*#Deterministic Formulation#*
Equation01..             F=e=C_WT+C_PV+10*C_BESS+C_grid;
Equation02..             C_WT=e=Sum(wi, Sum(t,Com_WT*Ph_WT(wi,t)*tau) );
Equation03..             C_PV=e=Sum(st, (Sum(t,Com_PV*Ph_PV(st, t)*tau) ));
Equation04..             C_BESS=e=Sum(b, Sum(t, Cdeg_BESS(b,t)      ) );
Equation05..             C_grid=e=Sum(t,C_buy(t)*P_def(t)-C_sell(t)*P_sur(t))*tau;
*-------------------------------------------------------Constraints*---------------------------------------------------*

*#Battery Energy Storage System#*
Equation06(b,t)..          P_ch(b,t)=l=beta_ch(b,t)*Pmax_ch;
Equation07(b,t)..          P_ch(b,t)=g=beta_ch(b,t)*Pmin_ch;
Equation08(b,t)..          P_dch(b,t)=l=beta_dch(b,t)*Pmax_dch;
Equation09(b,t)..          P_dch(b,t)=g=beta_dch(b,t)*Pmin_dch;
Equation10(b,t)..          beta_ch(b,t)+beta_dch(b,t)=l=1;
Equation11(b,t)..          P_B(b,t)=e=P_ch(b,t)*eta_ch-P_dch(b,t)/eta_dch;
Equation12(b,t)..          E_B(b,t)=e=E0_B$(Ord(t)=1)+E_B(b,t-1)$(Ord(t)>1)+P_B(b,t)*tau;
Equation13(b,t)..          E_B(b,t)/E_cap =l= SoCup_B(b,t);
Equation14(b,t)..          E_B(b,t)/E_cap =g= SoClow_B(b,t);
Equation15(b,t)..          E_B(b,t)/E_cap =l= SoCmax_B;
Equation16(b,t)..          E_B(b,t)/E_cap =g= SoCmin_B;
Equation17(b,t)$(Ord(t)=Card(t))..
                           E_B(b,t)=e=E0_B;
Equation18(b,t)..          bb(b,t)=e=b_ch(b,t)+b_dch(b,t);
Equation19(b,t)..          b_ch(b,t)=l=beta_ch(b,t);
Equation20(b,t)..          b_ch(b,t)=l=beta_ch(b,t-1);
Equation21(b,t)..          b_ch(b,t)=g=beta_ch(b,t)+beta_ch(b,t-1)-1;
Equation22(b,t)..          b_dch(b,t)=l=beta_dch(b,t);
Equation23(b,t)..          b_dch(b,t)=l=beta_dch(b,t-1);
Equation24(b,t)..          b_dch(b,t)=g=beta_dch(b,t)+beta_dch(b,t-1)-1;
Equation25(b,t)..          E0_cum(b,t-1)=l=bb(b,t)*U;
Equation26(b,t)..          E0_cum(b,t-1)=g=bb(b,t)*L;
Equation27(b,t)..          E_cum(b,t-1)-E0_cum(b,t-1)=l=(1-bb(b,t))*U;
Equation28(b,t)..          E_cum(b,t-1)-E0_cum(b,t-1)=g=(1-bb(b,t))*L;
Equation29(b,t)..          E_cum(b,t) =e= E_B(b,t);
Equation30(b,t)..          Cdeg_BESS(b,t)=e=C_deg*(E_B(b,t)/E_cap-E_B(b,t-1)/E_cap);
Equation31(b,t)..          SoCup_B(b,t)-SoClow_B(b,t)=e=phi;
Equation32(b,t)..          SoCup_B(b,t)=g=SoClow_B(b,t);
*#Grid#*
Equation33(t)..          P(t)=e=P_def(t)-P_sur(t);
Equation34(t)..          P_def(t)=l=1e3*I_def(t);
Equation35(t)..          P_sur(t)=l=1e3*I_sur(t);
Equation36(t)..          I_def(t)+I_sur(t)=l=1;
*#Uncertainty#*
Equation37(wi,t)..       Ph_WT(wi,t)=l=Wind_Up(t);
Equation38(wi,t)..       Ph_WT(wi,t)=g=Wind_Down(t);
Equation39(st,t)..       Ph_PV(st,t)=l=PV_Up(t);
Equation40(st,t)..       Ph_PV(st,t)=g=PV_Down(t);
*#Balance#*
Equation41(t)..          Sum(st, Ph_PV(st,t)) +Sum(wi, Ph_WT(wi,t)) +P_def(t) - P_sur(t) - Sum(b,P_ch(b,t)) + Sum(b, P_dch(b,t)) =e=Load_Up(t);
*######################################################################################################################*
*                                           -Model Definition & Option Settings-                                       *
*######################################################################################################################*
Model MGO
/
Equation01,Equation02,Equation03,Equation04,Equation05,Equation06,Equation07,Equation08,Equation09,Equation10,Equation11
Equation12,Equation15,Equation16,Equation17,Equation33 ,Equation30
Equation34,Equation35,Equation36,Equation37,Equation38,Equation39,Equation40,Equation41
/;
Option MIP=CPLEX;
Option Optca=0;
Option Optcr=0;
*######################################################################################################################*
*                                                  -Problem Solving-                                                   *
*######################################################################################################################*

Solve MGO Using MIP Minimizing F;
Parameter Fig4(*,t),Fig5(*,t),Fig6(*,t), obj_val(t), Marg(t),deg;
Fig4('Grid',t)=P.l(t)+1E-7;
Fig4('Price',t)=C_buy(t);
Fig6('Wind',t)=Sum(wi, Ph_WT.l(wi,t));
Fig6('PV',t)=Sum(st, Ph_PV.l(st,t));
Fig5('Power',t)=Sum(b,P_B.l(b,t))+1E-7;
*Fig5('Up',t)=Sum(b, SoCup_B.l(b,t));
*Fig5('Down',t)=Sum(b,SoClow_B.l(b,t));
*Fig5('Opt',t)=Sum(b,E_B.l(b,t)/E_cap);

obj_val(t)=Sum(wi, Com_WT*Ph_WT.l(wi,t)*tau)
          +Sum(st, Com_PV*Ph_PV.l(st, t)*tau)
          +Sum(b,  Cdeg_BESS.l(b,t)      )
          +(C_buy(t)*P_def.l(t)-C_sell(t)*P_sur.l(t))*tau+1e-7;


Marg(t)=Equation41.m(t)+1E-7;
deg= Sum(b, Sum(t, abs(Cdeg_BESS.l(b,t))      ) );
display obj_val,Marg,deg;

$ontext
Set it /iter1/;
Scalar Stop /0/;
Parameter VarX(j,it,*,t),VarY(it,*,t),VarU(it,*,*,t),Log(it,*),Fig4(*,t),Fig5(*,t),Fig6(*,t);
Loop(it$(Not Stop),
If(Ord(it)=1,
Load_Up(t)=HourlyData(t,'Load');
Load_Down(t)=HourlyData(t,'Load');
Wind_Up(t)=HourlyData(t,'WT');
Wind_Down(t)=HourlyData(t,'WT');
PV_Up(t)=HourlyData(t,'PV');
PV_Down(t)=HourlyData(t,'PV');
Else
alpha.up(j,t)=1;
alpha.lo(j,t)=0;
P_ch.up(t)=Inf;
P_ch.lo(t)=0;
P_dch.up(t)=Inf;
P_dch.lo(t)=0;
);
Solve MGO Using MIP Minimizing F;
Fig6('Wind',t)=Ph_WT.l(t);
Fig6('PV',t)=Ph_PV.l(t);
Log(it,'Master')=F.l;
alpha.fx(j,t)=alpha.l(j,t);
VarX(j,it,'Alpha',t)=alpha.l(j,t);
P_ch.fx(t)=P_ch.l(t);
P_dch.fx(t)=P_dch.l(t);
VarY(it,'Charge',t)=P_ch.l(t);
VarY(it,'Discharge',t)=P_dch.l(t);
Load_Up(t)=HourlyData(t,'Load_Up');
Load_Down(t)=HourlyData(t,'Load_Down');
Wind_Up(t)=HourlyData(t,'WT_Up');
Wind_Down(t)=HourlyData(t,'WT_Down');
PV_Up(t)=HourlyData(t,'PV_Up');
PV_Down(t)=HourlyData(t,'PV_Down');
Solve MGO Using MIP Minimizing F;
Log(it,'Optimistic')=F.l;
VarU(it,'Opt','Load',t)=Ph_LDp.l(t);
VarU(it,'Opt','Wind',t)=Ph_WT.l(t);
VarU(it,'Opt','PV',t)=Ph_PV.l(t);
Solve MGO Using MIP Maximizing F;
Log(it,'Pessimistic')=F.l;
VarU(it,'Pes','Load',t)=Ph_LDp.l(t);
VarU(it,'Pes','Wind',t)=Ph_WT.l(t);
VarU(it,'Pes','PV',t)=Ph_PV.l(t);
Load_Up(t)=VarU(it,'Pes','Load',t);
Load_Down(t)=VarU(it,'Pes','Load',t);
Wind_Up(t)=VarU(it,'Pes','Wind',t);
Wind_Down(t)=VarU(it,'Pes','Wind',t);
PV_Up(t)=VarU(it,'Pes','PV',t);
PV_Down(t)=VarU(it,'Pes','PV',t);
If(ABS(Log(it,'Master')-Log(it,'Pessimistic'))<=0.001,
Stop=1;
P_ch.up(t)=Inf;
P_ch.lo(t)=0;
P_dch.up(t)=Inf;
P_dch.lo(t)=0;
);
);
Fig4('Before',t)=Ph_LD(t);
Fig4('After',t)=Ph_LDp.l(t);
Fig5('Up',t)=SoCup_B.l(t)*100;
Fig5('Down',t)=SoClow_B.l(t)*100;
Display Log;
Ph_LD(t)=HourlyData(t,'Load_Up');
Wind_Up(t)=HourlyData(t,'WT_Down');
Wind_Down(t)=HourlyData(t,'WT_Down');
PV_Up(t)=HourlyData(t,'PV_Down');
PV_Down(t)=HourlyData(t,'PV_Down');
SoCup_B.fx(t)=SoCup_B.l(t);
SoClow_B.fx(t)=SoClow_B.l(t);
Solve MGO Using MIP Minimizing F;
Fig5('Opt',t)=E_B.l(t)/E_cap*100;
$offtext
*######################################################################################################################*
*                                                      -Outputs-                                                       *
*######################################################################################################################*
execute_unload 'Results.gdx';
$onecho > ResultData.txt
Par=Fig4 Rng=Figs!A1
Par=Fig5 Rng=Figs!A22 Rdim=1 Cdim=1
Par=Fig6 Rng=Figs!A68 Rdim=1 Cdim=1
Par=obj_val Rng=Figs!A81
Par=Marg Rng=Figs!A90
$offecho
Execute 'gdxxrw Results.gdx epsout=0 @ResultData.txt';
*execute '=gdxviewer Results.gdx';

