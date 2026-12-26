"""Generate single-phase rectangular grids and categorical datasets for release 2."""
import math
from thermo.interaction_parameters import IPDB
import csv
from pathlib import Path
import chemicals as chem
from chemicals.vapor_pressure import Psat_data_AntoinePoling
from chemicals.heat_capacity import Cp_data_Poling
from fluids.piping import schedule_lookup,wire_schedules
from fluids.friction import _roughness
from ht.insulation import building_materials
import CoolProp.CoolProp as C

def finite(vals):
    return all(v is not None and math.isfinite(v) for v in vals)

def expand(add,transport,sat,data):
    def category(key,cols,records):
        assert len(records)>0
        names=sorted(records)
        rows=[[float(format(v,'.10g')) for v in records[name]] for name in names]
        assert all(finite(row) and len(row)==len(cols.split()) for row in rows)
        data[key]=dict(axes={key+'ID':list(range(len(names)))},categories=names,rows=rows,cols=cols.split())

    for key,fluid,lo,hi in [('ammonia','Ammonia',-25,250),('hydrogen','Hydrogen',-50,400),
                            ('helium','Helium',-50,400),('vapor','Water',101,400)]:
        add(key,dict(T=range(lo,hi+1)),transport(fluid,'heat'))

    def single(fluid):
        s=C.AbstractState('HEOS',fluid)
        def fn(t,p):
            s.update(C.PT_INPUTS,p*1000,t+273.15)
            return dict(v=1/s.rhomass(),rho=s.rhomass(),h=s.hmass()/1000,u=s.umass()/1000,
                        s=s.smass()/1000,cp=s.cpmass()/1000,beta=s.isobaric_expansion_coefficient())
        return fn
    for key,temps,press in [
        ('lowSteam',range(105,201,5),sorted([101.325,*range(5,116,1)])),
        ('midSteam',range(265,601,5),range(1500,5001,50)),
        ('highSteam',range(345,701,5),range(5000,15001,125)),
        ('powerSteam',range(400,801,5),range(15000,30001,250)),
        ('hotWater',range(5,301,5),range(9000,30001,250)),
        ('warmWater',range(5,251,5),range(4000,9001,100)),
        ('coldWater',range(5,96,5),range(100,1101,25))]:
        add(key,dict(T=temps,P=press),single('Water'))
    for key,name,lo,hi in [('sodium','LiqNa',130,650),('glycol','MEG-50%',0,90),
                               ('glycerol','MGL-50%',0,40),('thermalOil','T66',25,280)]:
        add(key,dict(T=range(lo,hi+1)),incompressible(name))
    from fluids.flow_meter import C_Reader_Harris_Gallagher
    def orifice(re,b):
        # C is dimensionless. Unit reference viscosity and density set the target Re.
        return dict(orificeC=C_Reader_Harris_Gallagher(.1,.1*b,1,1,math.pi*.1*re/4,'corner'))
    add('orifice',dict(Re=[10**(4+i/30) for i in range(61)],boreRatio=[i/100 for i in range(20,71,2)]),orifice)
    for code,fluid,lo,hi in [('r717','Ammonia',-50,100),('r290','Propane',-50,90),
          ('r22','R22',-50,90),('r410','R410A',-45,65)]:
        add(code,dict(T=range(lo,hi+1)),sat(fluid,'T') if code!='r410' else blend(fluid))
    add('r134aGas',dict(T=range(45,151,3),P=range(100,1001,20)),single('R134a'))

    def sigma(t):
        return {k:C.PropsSI('I','Q',0,'T',t+273.15,f)*1000 for k,f in
                [('sigWater','Water'),('sigEtOH','Ethanol'),('sigMet','Methanol'),('sigNH3','Ammonia')]}
    add('surface',dict(T=range(1,111)),sigma)

    gaslist=['Air','Nitrogen','Oxygen','CarbonDioxide','CarbonMonoxide','Water','Hydrogen','Methane']
    def ideal(fluid):
        state=C.AbstractState('HEOS',fluid)
        R=state.gas_constant()
        def raw(temp):
            state.specify_phase(C.iphase_gas)
            state.update(C.DmolarT_INPUTS,100000/(R*temp),temp)
            return state.hmolar_idealgas(),state.umolar_idealgas(),state.smolar_idealgas(),state.cp0molar()
        h0,u0,s0,_=raw(298.15)
        def fn(t):
            h,u,s,cp=raw(t+273.15)
            pr=math.exp((s-s0)/R)
            return dict(hig=(h-h0)/1000,uig=(u-u0)/1000,sig=s-s0,cpig=cp,prig=pr,vrig=(t+273.15)/298.15/pr)
        return fn
    for i,fluid in enumerate(gaslist):
        add('ideal'+str(i),dict(T=range(0,1501,5)),ideal(fluid))

    # Capture accessible pure compounds only. Skip unavailable properties, never fill them with zeros.
    crc=Path(chem.__file__).parent/'Heat Capacity'/'CRC Standard Thermodynamic Properties of Chemical Substances.tsv'
    with crc.open(encoding='utf8') as f:
        standard={r['CAS']:r for r in csv.DictReader(f,delimiter='\t')}
    crit,antoine,poling,formation,lj,physical,volumes={},{},{},{},{},{},{}
    for fluid in sorted(C.FluidsList()):
        try:
            s=C.AbstractState('HEOS',fluid)
            if s.fluid_param_string('pure')!='true':continue
            cas=C.get_fluid_param_string(fluid,'CAS')
            tc=s.T_critical()
            pc=s.p_critical()
            v=1/s.rhomolar_critical()
            vals=[tc,pc/1e6,v*1e6,pc*v/(s.gas_constant()*tc),s.acentric_factor(),1000*s.molar_mass()]
            if not finite(vals) or cas in ('','N/A'): continue
            crit[fluid]=vals
        except (ValueError,RuntimeError):continue
        for df,out,columns in [(Psat_data_AntoinePoling,antoine,'A B C Tmin Tmax'),(Cp_data_Poling,poling,'a0 a1 a2 a3 a4 Tmin Tmax')]:
            if cas in df.index:
                row=list(df.loc[cas,columns.split()].values)
                if finite(row):out[fluid]=row
        info=standard.get(cas,{})
        if info.get('Hfg') and info.get('Gfg'):
            formation[fluid]=[float(info[x])/1000 for x in ('Hfg','Gfg')]
        params=[chem.molecular_diameter(cas),chem.Stockmayer(cas),vals[-1]]
        if finite(params):lj[fluid]=params
        try:
            s.update(C.PQ_INPUTS,101325,0)
            tb=s.T()
            vm=1e6/s.rhomolar()
            hf=s.hmolar()
            s.update(C.PQ_INPUTS,101325,1)
            volumes[fluid]=[tb,vm,(s.hmolar()-hf)/1000]
            vals2=[vals[-1],chem.Tm(cas),tb,chem.Hfus(cas),(s.hmolar()-hf)/1000]
            if finite(vals2):physical[fluid]=vals2
        except (ValueError,RuntimeError):continue
    for key,cols,records in [('critical','tc pc vc zc omega mw',crit),('antoine','antA antB antC tmin tmax',antoine),
        ('poling','a0 a1 a2 a3 a4 tmin tmax',poling),('formation','hfstd gfstd',formation),
        ('lj','sigmaLJ epsLJ mw',lj),('volumes','tb vm vap',volumes),('physical','mw tm tb melt vap',physical)]:
        category(key,cols,records)
        print(key,len(records))
    for schedule in ['40','80']:
        records={f'NPS {n:g} in':[o,i,t,math.pi*i*i/4] for n,i,o,t in zip(*schedule_lookup[schedule])}
        category('pipe'+schedule,'od bore thick area',records)
    gauges,inch,metric,_=wire_schedules['BWG']
    category('bwg','thick inch',{f'BWG {int(n):02d}':[m*1000,i] for n,i,m in zip(gauges,inch,metric) if n>=1})
    roughness={k:[v*1000] for k,v in _roughness.items() if k!='Steel'}
    roughness.update({'Commercial steel':[.045],'Drawn copper tubing':[.0015],'Smooth PVC':[.0015]})
    category('roughness','roughMM',roughness)
    materials={name:[rho,cp/1000,k,k/(rho*cp)] for name,(rho,k,cp) in building_materials.items()
               if finite([rho,k,cp]) and min(rho,k,cp)>0}
    category('materials','rho cp k alpha',materials)
    print('materials',len(materials))
    pairs={}
    for key,first,second in [('ethanolVLE','Ethanol','Water'),('methanolVLE','Methanol','Water'),
                            ('acetoneVLE','Acetone','Water'),('hexaneVLE','n-Hexane','n-Heptane')]:
        cas=[C.get_fluid_param_string(f,'CAS') for f in (first,second)]
        b=IPDB.get_ip_asymmetric_matrix('ChemSep NRTL',cas,'bij')
        alpha=IPDB.get_ip_asymmetric_matrix('ChemSep NRTL',cas,'alphaij')[0][1]
        if key!='hexaneVLE':
            assert b[0][1] or b[1][0]
            pairs[first+' / '+second]=[b[0][1],b[1][0],alpha]
        add(key,dict(xi=[i/10 for i in range(1001)]),equilibrium(first,second,b,alpha))
    category('nrtl','b12 b21 nonrandom',pairs)

def incompressible(name):
    def properties(t):
        def at(key):
            return C.PropsSI(key,'T',t+273.15,'P',101325,'INCOMP::'+name)
        rho,cp,mu,k=[at(key) for key in ['D','C','V','L']]
        return dict(rho=rho,cp=cp/1000,mu=mu*1000,k=k,nu=mu/rho,Pr=mu*cp/k,
                    alpha=k/(rho*cp),beta=-at('d(Dmass)/d(T)|P')/rho)
    return properties

def equilibrium(first,second,b,alpha):
    from scipy.optimize import brentq
    a,c=[C.AbstractState('HEOS',f) for f in (first,second)]
    def state(percent):
        x=percent/100
        y=1-x
        def values(t):
            a.update(C.QT_INPUTS,0,t)
            c.update(C.QT_INPUTS,0,t)
            i,j=b[0][1]/t,b[1][0]/t
            g,h=math.exp(-alpha*i),math.exp(-alpha*j)
            ga=math.exp(y*y*(j*(h/(x+y*h))**2+i*g/(y+x*g)**2))
            gb=math.exp(x*x*(i*(g/(y+x*g))**2+j*h/(x+y*h)**2))
            p1=x*ga*a.p()
            p2=y*gb*c.p()
            return p1+p2,p1/(p1+p2),ga,gb
        t=brentq(lambda temp:values(temp)[0]-101325,310,385)
        _,fraction,ga,gb=values(t)
        return dict(T=t-273.15,yi=fraction*100,g1=ga,g2=gb)
    return state

def blend(fluid):
    def fn(t):
        def at(key,q):
            return C.PropsSI(key,'Q',q,'T',t+273.15,fluid)
        return dict(pbub=at('P',0)/1000,pdew=at('P',1)/1000,hf=at('H',0)/1000,hg=at('H',1)/1000)
    return fn
