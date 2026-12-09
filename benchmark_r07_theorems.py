"""Reproduce R07 public-table and synthetic benchmarks. Python 3.11+, matplotlib."""
from copy import deepcopy
from decimal import Decimal, localcontext
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
import argparse
import json
import random
import math

INPUTS = json.loads(r'''{"Tl":{"reported":"0.77","groups":{"region":[["192","0.74"],["135","0.72"],["96","0.57"],["162","0.56"],["72","0.54"],["105","0.50"],["141","0.59"],["92","0.59"]],"geology":[["114","0.61"],["80","0.65"],["95","0.52"],["60","0.47"],["40","0.57"],["43","0.79"],["52","0.64"],["32","0.51"],["120","0.63"],["84","0.79"],["115","0.50"],["50","1.1"],["7","0.64"],["51","0.47"],["52","0.62"]],"pedology":[["57","0.64"],["38","0.71"],["69","0.61"],["55","0.62"],["72","0.50"],["72","0.61"],["319","0.60"],["99","0.55"],["80","0.64"],["15","0.56"],["93","0.61"],["21","0.87"],["5","0.50"]]},"doi":"https://doi.org/10.46763/GEOL2539115s"},"U":{"reported":"2.5","groups":{"region":[["192","3.0"],["135","2.0"],["96","1.4"],["162","2.1"],["72","1.6"],["105","1.9"],["141","2.3"],["92","2.1"]],"geology":[["114","2.4"],["80","2.1"],["95","1.7"],["60","1.8"],["40","1.7"],["120","1.7"],["52","1.6"],["32","1.5"],["43","2.0"],["84","3.7"],["115","2.1"],["50","3.6"],["7","2.1"],["51","1.5"],["52","2.3"]],"pedology":[["57","2.0"],["38","1.7"],["69","2.3"],["55","2.2"],["72","1.6"],["72","2.3"],["319","2.1"],["99","1.8"],["80","2.4"],["15","1.5"],["93","2.4"],["21","2.9"],["5","1.1"]]},"doi":"https://doi.org/10.3390/min15101063"},"Th":{"reported":"11","groups":{"region":[["192","12"],["135","9.7"],["96","7.2"],["162","11"],["72","8.2"],["105","8.4"],["141","9.1"],["92","9.4"]],"geology":[["114","11"],["80","10"],["95","9.4"],["60","9.9"],["40","8.6"],["120","10"],["52","8.5"],["32","7.5"],["43","9.2"],["84","12"],["115","8.0"],["50","16"],["7","8.0"],["51","7.1"],["52","9.3"]],"pedology":[["57","10"],["38","9.2"],["69","11"],["55","10"],["72","8.9"],["72","8.7"],["319","11"],["99","8.8"],["80","9.7"],["15","7.9"],["93","11"],["21","12"],["5","6.4"]]},"doi":"https://doi.org/10.3390/min15101063"}}''')
GROUP_NAMES = ('region', 'geology', 'pedology')

def rounding(token):
    half = F(1, 2 * 10 ** len(token.partition('.')[2]))
    value = F(token)
    return value - half, value + half

def aggregate(rows):
    n = sum(int(count) for count, _ in rows)
    assert n == 995 and all(int(count) > 0 for count, _ in rows)
    return tuple(sum(int(count)*rounding(token)[i] for count, token in rows)/n for i in range(2))

def meet(intervals):
    intervals = list(intervals)
    return max(x[0] for x in intervals), min(x[1] for x in intervals)

def gap(interval):
    return max(F(0), interval[0]-interval[1])

def show(x):
    return {'exact': str(x), 'decimal': float(x)}

def pair(x):
    return [show(v) for v in x]

def ratio(num, den):
    assert 0 <= num[0] <= num[1] and 0 < den[0] <= den[1]
    return num[0]/den[1], num[1]/den[0]

def d(value):
    return Decimal(value.numerator)/Decimal(value.denominator)

def log2(value):
    assert value > 0
    with localcontext() as ctx:
        ctx.prec = 55
        return str(d(value).ln()/Decimal(2).ln())

def median_enclosure(group_median_intervals):
    return min(lo for lo,_ in group_median_intervals), max(hi for _,hi in group_median_intervals)

def transformed_enclosure(groups, lam, offset=Decimal(0)):
    """Numerical quasi-arithmetic mean envelope, not directed-rounded."""
    with localcontext() as ctx:
        ctx.prec=55
        def forward(x):
            if x <= 0:
                raise ValueError('Box-Cox requires a positive shifted domain')
            return x.ln() if not lam else ((lam*x.ln()).exp()-1)/lam
        def inverse(y):
            return (y.exp() if not lam else ((1+lam*y).ln()/lam).exp())-offset
        n=sum(int(count) for count,_ in groups)
        assert n>0
        return tuple(inverse(sum(int(count)*forward(d(bounds[i])+offset)
                                 for count,bounds in groups)/n) for i in (0,1))

def serial_intervals(intervals):
    return {k: pair(v) for k,v in intervals.items()}

def audit(groups, printed):
    intervals={'national':rounding(printed), **{k:aggregate(rows) for k,rows in groups.items()}}
    groups_only=meet(intervals[k] for k in GROUP_NAMES)
    joint=meet(intervals.values())
    return intervals,groups_only,joint

def finite_edit_control(tokens, allowed):
    for number in range(len(tokens)+1):
        for positions in combinations(range(len(tokens)),number):
            for replacements in product(allowed,repeat=number):
                candidate=list(tokens)
                for index,value in zip(positions,replacements):
                    candidate[index]=value
                if not gap(meet(map(rounding,candidate))):
                    return number,candidate
    raise AssertionError('No feasible witness on search grid')

def run():
    median=median_enclosure([(F(1),F(2)),(F(4),F(5))])
    assert median==(1,5)
    shifted=[(1,(F(1),F(1))),(1,(F(4),F(4)))]
    geom_control=transformed_enclosure(shifted,Decimal(0))
    linear=transformed_enclosure(shifted,Decimal(1))
    assert all(abs(x-Decimal(2))<Decimal('1e-50') for x in geom_control)
    assert all(abs(x-Decimal('2.5'))<Decimal('1e-50') for x in linear)
    cases={e:audit(v['groups'],v['reported']) for e,v in INPUTS.items()}
    tl=INPUTS['Tl']
    alt=deepcopy(tl['groups'])
    assert alt['pedology'][6]==['319','0.60']
    alt['pedology'][6][1]='0.63'
    fixed= audit(alt,'0.62')
    assert fixed[2]==(F(122687,199000),F(123413,199000))
    assert gap(audit(tl['groups'],'0.62')[2])
    swap=deepcopy(tl['groups'])
    assert [swap['geology'][i][0] for i in (5,8)]==['43','120']
    swap['geology'][5][0],swap['geology'][8][0]=swap['geology'][8][0],swap['geology'][5][0]
    swapped=audit(swap,'0.77')
    swap_repaired=deepcopy(swap)
    assert swap_repaired['geology'][5]==['120','0.79']
    swap_repaired['geology'][5][1]='0.64'
    swap_repaired['pedology'][6][1]='0.63'
    swap_witness=audit(swap_repaired,'0.62')
    assert swap_witness[2]==(F(123,200),F(123413,199000))
    assert all(gap(meet([a,b]))>0 for a,b in combinations(swapped[0].values(),2))
    assert gap(cases['Tl'][1])==F(297,49750)
    def conflict_graph(intervals):
        edges=[(x,y) for x,y in combinations(intervals,2)
               if gap(meet([intervals[x],intervals[y]]))]
        for count in range(len(intervals)+1):
            covers=[list(selection) for selection in combinations(intervals,count)
                    if all(x in selection or y in selection for x,y in edges)]
            if covers:
                return {'edges':edges,'minimum_cover_size':count,'minimum_covers':covers}
    graphs={e:conflict_graph(case[0]) for e,case in cases.items()}
    assert graphs['Tl']['minimum_covers']==[['national','pedology']]
    assert conflict_graph(swapped[0])['minimum_cover_size']==3
    assert all(gap(cases[e][2])>0 for e in cases)
    assert all(gap(cases[e][1])==0 for e in ('U','Th'))
    finite=[{'input':t,'minimum':finite_edit_control(t,('1.0','2.0','3.0','4.0'))}
            for t in [('1.0','1.0','1.0','1.0'),('3.0','1.0','1.0','1.0'),
                      ('3.0','1.0','1.0','2.0'),('1.0','2.0','3.0','4.0')]]
    assert [x['minimum'][0] for x in finite]==[0,1,2,3]
    def summarize(case):
        intervals,grp,joint=case
        return {'intervals':serial_intervals(intervals),'group_bounds':pair(grp),
                'joint_bounds':pair(joint),'group_gap':show(gap(grp)),'joint_gap':show(gap(joint))}
    # Igeo difference uses Igeo(C; printed) minus Igeo(C; candidate).
    def geo_class(concentration, background):
        score_ratio=concentration/(F('1.5')*background)
        return sum(score_ratio>2**i for i in range(6))
    geo=[]
    for step in ('0.15','0.30','0.55'):
        printed=F('1.50')
        alternate=printed-F(step)
        geo.append({'background_difference':show(F(step)),
                    'log2_argument':show(alternate/printed),
                    'delta_igeo_high_precision_decimal':log2(alternate/printed),
                    'synthetic_samples':[{'C':show(c),'printed_igeo':log2(c/(F('1.5')*printed)),
                                           'alternate_igeo':log2(c/(F('1.5')*alternate)),
                                           'printed_class':geo_class(c,printed),'alternate_class':geo_class(c,alternate)}
                                          for c in map(F,('0.5','1.5','2','3','4','6','8','12','24'))]})
    distortion={}
    for e,(intervals,group,_) in cases.items():
        paper=F(INPUTS[e]['reported'])
        backgrounds=({'common':group} if not gap(group)
                     else {k:intervals[k] for k in GROUP_NAMES})
        distortion[e]={k:{'candidate_background_mg_kg':pair(b),
                          'log2_arguments_exact':pair([v/paper for v in b]),
                          'delta_igeo_high_precision_decimal':[log2(v/paper) for v in b],
                          'conditional_ef_multiplier_if_reference_unchanged':pair([v/paper for v in b])}
                       for k,b in backgrounds.items()}
    # Deterministic positive paired fixture, with exact geometric means on powers of 2.
    u=[F(1),F(2),F(4),F(8)]
    th=[F(2),F(2),F(8),F(32)]
    arith=sum(th)/sum(u)
    # Product ratio = 16, fourth root = 2.
    geom=F(2)
    assert arith==F(44,15) and geom**4==F(16)
    controls=[ratio((F(4),F(6)),(F(2),F(3))),ratio((F(7),F(8)),(F(2),F(3)))]
    assert gap(meet(controls))==0
    disjoint=ratio((F(10),F(11)),(F(2),F(3)))
    assert gap(meet([controls[0],disjoint]))>0
    rng=random.Random(707)
    sample=[]
    for _ in range(96):
        x,y=rng.gauss(0,1),rng.gauss(0,1)
        sample.append((F(f'{math.exp(0.9+0.35*x):.8f}'),
                       F(f'{math.exp(2.2+0.5*(0.6*x+0.8*y)):.8f}')))
    with localcontext() as ctx:
        ctx.prec=45
        gm=lambda vals: (sum(d(v).ln() for v in vals)/len(vals)).exp()
        sample_ar=sum(t for u,t in sample)/sum(u for u,t in sample)
        sample_geo=gm([t for u,t in sample])/gm([u for u,t in sample])
        grouped=[]
        for size in (2,3,4):
            groups=[sample[i::size] for i in range(size)]
            arithmetic=sum(sum(t for u,t in g) for g in groups)/sum(sum(u for u,t in g) for g in groups)
            gmean=lambda idx: (sum(len(g)*gm([row[idx] for row in g]).ln() for g in groups)/96).exp()
            geometric=gmean(1)/gmean(0)
            assert arithmetic==sample_ar and abs(geometric-sample_geo)<Decimal('1e-40')
            grouped.append({'group_sizes':[len(g) for g in groups], 'arithmetic_ratio':show(arithmetic),
                            'geometric_ratio_high_precision_decimal':str(geometric)})
    boxes={k:{e:cases[e][0][k] for e in ('U','Th')} for k in ('national',*GROUP_NAMES)}
    ratios={k:ratio(v['Th'],v['U']) for k,v in boxes.items()}
    shared=meet(ratios.values())
    assert not gap(shared)
    assert shared==(F(195029,42821),F(230,49))
    return {'revision':'R07','inputs':INPUTS,
      'assumptions':['Counts and printed decimal places are taken as published.',
        'Each partition is exhaustive over identical eligible observations within an analyte.',
        'Test A uses arithmetic means and conservative nearest-rounding intervals.',
        'The candidate background is a sensitivity scenario, not an independently established baseline.',
        'Ratio rectangles are marginal outer bounds and impose no paired-observation dependence.'],
      'experiments':{
       '1A':{'status':'PASS','kind':'synthetic finite exhaustive edit grid','cases':finite,
             'auxiliary_median':pair(median),'auxiliary_geometric':[str(x) for x in geom_control],
             'auxiliary_box_cox_lambda_1':[str(x) for x in linear]},
       '1B':{'status':'PASS','kind':'public summary replication and hypothetical perturbations',
             'published':{e:summarize(a) for e,a in cases.items()},'tl_two_edits':summarize(fixed),'tl_swap':summarize(swapped),
             'conflict_graphs':graphs,'swap_conflict_graph':conflict_graph(swapped[0]),
             'tl_swap_three_edit_witness':summarize(swap_witness)},
       '2A':{'status':'PASS','kind':'synthetic sensitivity','positive_background_scenarios':geo},
       '2B':{'status':'PASS_CONDITIONAL_SENSITIVITY','results':distortion,
             'tl_scope':'Separate partitions; no common Tl background inferred.',
             'ef_scope':'Multiplier only with unchanged positive reference; absolute site EF lacks inputs.'},
       '3A':{'status':'PASS','kind':'synthetic paired powers of two and interval controls',
             'U':list(map(show,u)),'Th':list(map(show,th)),
             'ratio_of_arithmetic_means':show(arith),'ratio_of_geometric_means':show(geom),
             'compatible_pair':list(map(pair,controls)),'disjoint_example':pair(disjoint),
             'lognormal_fixture':{'seed':707,'n':96,'rounding_for_simulated_values':'eight decimals',
                                  'arithmetic_ratio':show(sample_ar),'geometric_ratio_high_precision_decimal':str(sample_geo),
                                  'partition_reconstructions':grouped}},
       '3B':{'status':'PASS_WITH_NONIDENTIFICATION','kind':'public',
             'rectangles':{k:serial_intervals(v) for k,v in boxes.items()},
             'ratio_outer_bounds':serial_intervals(ratios),'common_ratio_outer_bound':pair(shared),
             'finding':'Ratio envelopes overlap despite incompatible national and group marginals.'}}}

def figures(result,out):
    import matplotlib.pyplot as plt
    from matplotlib.patches import Rectangle
    E=result['experiments']
    palette=['#0072B2','#009E73','#CC79A7','#D55E00']
    def lims(seq):
        return [x['decimal'] for x in seq]
    def draw(ax,case,title):
        for j,(name,b) in enumerate(case['intervals'].items()):
            x=lims(b); ax.hlines(j,*x,lw=4,color=palette[j]); ax.scatter(x,[j,j],s=10,color=palette[j])
        if not case['group_gap']['decimal']:
            ax.axvspan(*lims(case['group_bounds']),color=palette[1],alpha=.12)
        ax.set_yticks(range(4),case['intervals'].keys())
        ax.invert_yaxis()
        ax.set_title(title,loc='left'); ax.grid(axis='x',alpha=.2)
        ax.set_xlabel('Mean concentration (mg/kg)')
    def save(fig,name):
        fig.savefig(out/(name+'.png'),dpi=300)
        fig.savefig(out/(name+'.pdf'))
        plt.close(fig)
    fig,axs=plt.subplots(3,1,figsize=(8,7),layout='constrained')
    for ax,(e,c) in zip(axs,E['1B']['published'].items()):
        draw(ax,c,f"{e} | joint gap {c['joint_gap']['exact']} mg/kg")
    save(fig,'fig1_cross_partition_conflicts')
    fig,axs=plt.subplots(3,1,figsize=(8,7),layout='constrained')
    for ax,key,title in zip(axs,('published','tl_two_edits','tl_swap'),
                           ('Tl as printed','Tl: two-cell feasibility witness','Tl: hypothetical 43/120 count swap')):
        draw(ax,E['1B']['published']['Tl'] if key=='published' else E['1B'][key],title)
    save(fig,'fig2_tl_minimum_edit_witness')
    fig,axs=plt.subplots(3,1,figsize=(8,7),layout='constrained')
    for ax,(e, scenarios) in zip(axs,E['2B']['results'].items()):
        for i,(name,v) in enumerate(scenarios.items()):
            lo,hi=map(float,v['delta_igeo_high_precision_decimal'])
            ax.fill_between((.25,4),(lo,lo),(hi,hi),color=palette[i],alpha=.25,label=name)
        # The k=0 concentration threshold is 1.5 times the chosen background.
        for v in scenarios.values():
            a,b=lims(v['log2_arguments_exact'])
            ax.axvspan(1.5*a,1.5*b,color='grey',alpha=.10)
        ax.axvline(1.5,color='grey',ls=':',lw=.8)
        ax.axhline(0,color='black',lw=.7); ax.set_xscale('log')
        ax.set_title(e+' | sensitivity scenarios',loc='left')
        ax.set_ylabel('Delta Igeo'); ax.legend(loc='best')
    axs[-1].set_xlabel('Sample concentration / printed background')
    save(fig,'fig3_igeo_distortion_curves')
    fig,axs=plt.subplots(1,2,figsize=(9,4.8),layout='constrained')
    for i,(k,b) in enumerate(E['3B']['rectangles'].items()):
        u0,u1=lims(b['U']); t0,t1=lims(b['Th'])
        axs[0].add_patch(Rectangle((u0,t0),u1-u0,t1-t0,fc=palette[i],ec=palette[i],alpha=.25,label=k))
        lo,hi=lims(E['3B']['ratio_outer_bounds'][k]); axs[1].hlines(i,lo,hi,color=palette[i],lw=4)
    for slope in (4.4,4.6,4.8):
        axs[0].plot([2,2.6],[2*slope,2.6*slope],ls=':',lw=.75,color='grey')
    axs[0].set(xlabel='U (mg/kg)',ylabel='Th (mg/kg)',xlim=(2.0,2.6),ylim=(9.3,11.7))
    axs[0].legend(fontsize=8)
    axs[1].set(yticks=list(range(4)),yticklabels=list(E['3B']['rectangles']),xlabel='Th/U ratio outer bound')
    axs[1].grid(axis='x',alpha=.2)
    save(fig,'fig4_thu_ratio_envelopes')

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output',type=Path,default=Path('.'))
    opt=p.parse_args()
    opt.output.mkdir(parents=True,exist_ok=True)
    result=run()
    (opt.output/'R07_Exact_Results.json').write_text(json.dumps(result,indent=2)+'\n')
    figures(result,opt.output)
    print('R07: six experiments executed and four figures saved in PNG/PDF.')

if __name__=='__main__':
    main()
