# -*- coding: utf-8 -*-
"""Figures motivated by Figs. 2--7 of Lozitsky et al., Odesa (2026).

All numerical data are derived from the current run. The article figures are
NOT copied, and its reported magnetic-field strengths and correlation are NOT
used as assumed values. The original slit image (Fig. 1) cannot be reconstructed
from 1-D DAT profiles.
"""
from __future__ import annotations

import json
import math
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def L_coordinate(cuts, L_step_Mm, L_zero_cut):
    return (np.asarray(cuts, dtype=float) - L_zero_cut) * L_step_Mm


def _safe_line_name(line):
    return line['label'].replace(' ', '_').replace('.', '_')


def _read_two_columns(path):
    if not path.is_file():
        return None
    try:
        xy = np.loadtxt(path, usecols=(0, 1), ndmin=2)
        if xy.shape[0] < 3:
            return None
        return xy[:, 0], xy[:, 1]
    except Exception:
        return None


def _line_files(output_dir, cut, line):
    name = _safe_line_name(line)
    sd = output_dir / f'slice_{cut:02d}'
    ld = sd / 'DAT_lines_and_bisectors' / name
    n = _read_two_columns(ld / f's{cut}n_{name}_line.dat')
    v = _read_two_columns(ld / f's{cut}v_{name}_line.dat')
    bn = _read_two_columns(ld / f's{cut}n_{name}_bisector.dat')
    bv = _read_two_columns(ld / f's{cut}v_{name}_bisector.dat')
    return sd, n, v, bn, bv


def _save(fig, path):
    fig.tight_layout()
    fig.savefig(path, dpi=170, bbox_inches='tight')
    plt.close(fig)


def plot_halpha(output_dir, cuts, L_step_Mm, L_zero_cut):
    records=[]
    for cut in cuts:
        path=output_dir / f'slice_{cut:02d}' / 'halpha_emission.csv'
        if path.exists():
            rec=pd.read_csv(path).iloc[0].to_dict()
            rec['L_Mm']=(cut-L_zero_cut)*L_step_Mm
            records.append(rec)
    if not records:
        return
    df=pd.DataFrame(records).sort_values('L_Mm')
    df.to_csv(output_dir / 'article_Halpha_emission_by_L.csv', index=False, encoding='utf-8-sig')
    fig,ax=plt.subplots(figsize=(7,4.5))
    ax.plot(df['L_Mm'], df['I0_over_Icont'], 'o-', lw=1.3)
    ax.axhline(1, linestyle='--', color='grey', alpha=.8, label='Континуум = 1')
    ax.set(xlabel='L, Мм', ylabel=r'$I_0 / I_{cont}$',
           title='Емісія Hα у центрі лінії')
    ax.grid(alpha=.25); ax.legend(fontsize=8)
    _save(fig,output_dir / 'article_fig2_Halpha_emission_vs_L.png')


def plot_profiles_bisectors(output_dir, cut, line, stokes_mapping):
    sd,n,v,bn,bv=_line_files(output_dir,cut,line)
    if n is None or v is None:
        return
    fig,ax=plt.subplots(figsize=(7,4.6))
    label_n = 'n = I + V' if stokes_mapping=='n_plus' else ('n = I − V' if stokes_mapping=='v_plus' else 'Поляризація n (відповідність I±V невідома)')
    label_v = 'v = I − V' if stokes_mapping=='n_plus' else ('v = I + V' if stokes_mapping=='v_plus' else 'Поляризація v')
    x0=line['x0_mA']
    ax.plot(n[0]-x0,n[1], lw=1, label=label_n)
    ax.plot(v[0]-x0,v[1], lw=1, ls='--', label=label_v)
    for bis,dat,color in ((bn,n,'k'),(bv,v,'0.35')):
        if bis is None: continue
        x_b=bis[0]
        y_b=np.interp(x_b,dat[0],dat[1])
        ax.plot(x_b-x0, y_b, 'o-', ms=2.6, lw=1.3, color=color)
    ax.set(xlabel='Зміщення від табличного центра лінії, мÅ',
           ylabel=r'$I/I_{cont}$',
           title=f'Профілі та бісектори: {line["label"]}, розріз {cut}')
    ax.legend(fontsize=8);ax.grid(alpha=.2)
    _save(fig,sd / f'article_fig3_profiles_bisectors_{line["key"]}.png')


def plot_bisectors_comparison(output_dir,cut,lines):
    fig,ax=plt.subplots(figsize=(7,4.5))
    count=0
    for line in lines:
        _,n,v,bn,bv=_line_files(output_dir,cut,line)
        if n is None or v is None or bn is None or bv is None: continue
        colour=f'C{count%10}'
        x0=line['x0_mA']
        ax.plot(bn[0]-x0,np.interp(bn[0],n[0],n[1]),'o-', color=colour,
                lw=1.2,ms=2.5,label=line['label']+' (n)')
        ax.plot(bv[0]-x0,np.interp(bv[0],v[0],v[1]),'s--', color=colour,
                lw=1.0,ms=2.5,label=line['label']+' (v)')
        count+=1
    if not count:
        plt.close(fig);return
    ax.set(xlabel='Зміщення від відповідної лінії, мÅ',
           ylabel=r'$I/I_{cont}$',title=f'Бісектори вибраних ліній, розріз {cut}')
    ax.grid(alpha=.2)
    ax.legend(fontsize=7,ncol=2)
    _save(fig,output_dir / f'slice_{cut:02d}' / 'article_fig4_bisectors_selected_lines.png')


def plot_Bc_L(output_dir,lines,L_step_Mm,L_zero_cut):
    p=output_dir/'origin_Bc_table.csv'
    if not p.exists(): return
    df=pd.read_csv(p).rename(columns={'Номер розрізу':'cut'})
    df['L_Mm']=L_coordinate(df['cut'],L_step_Mm,L_zero_cut)
    df.to_csv(output_dir/'article_Bc_by_L.csv',index=False,encoding='utf-8-sig')
    fig,ax=plt.subplots(figsize=(7,4.6))
    for line in lines:
        key=line['key']
        if key not in df: continue
        y=pd.to_numeric(df[key], errors='coerce')
        ax.plot(df['L_Mm'],y,'o-',lw=1.2,label=line['label'])
    ax.axhline(0,color='grey',lw=.8)
    ax.set(xlabel='L, Мм',ylabel=r'$B_c$, Гс',
           title='Поздовжнє магнітне поле за ядрами ліній')
    ax.legend(fontsize=8);ax.grid(alpha=.2)
    _save(fig,output_dir/'article_fig5_Bc_vs_L.png')


def plot_BW_vs_Bc(output_dir, lines):
    p=output_dir/'summary_B_by_line.csv'
    if not p.exists():return
    df=pd.read_csv(p)
    if df.empty: return
    df['B_c_G']=pd.to_numeric(df['B_c_G'],errors='coerce')
    df['B_W_G']=pd.to_numeric(df['B_W_G'],errors='coerce')
    valid=df.dropna(subset=['B_c_G','B_W_G']).copy()
    valid=valid[np.isfinite(valid['B_c_G']) & np.isfinite(valid['B_W_G'])]
    valid[['cut','line_key','B_c_G','B_W_G']].to_csv(
        output_dir/'article_Bc_BW_pairs.csv',index=False,encoding='utf-8-sig')
    n=len(valid)
    # Requires at least 3 paired measurements and nonconstant Bc, BW.
    corr=slope=intercept=np.nan
    if n>=3 and valid['B_c_G'].std()>0 and valid['B_W_G'].std()>0:
        corr=float(valid['B_c_G'].corr(valid['B_W_G']))
        slope,intercept=map(float,np.polyfit(valid['B_W_G'],valid['B_c_G'],1))
    pd.DataFrame([{'n_paired_measurements':n,'pearson_r':corr,
                   'linear_fit_Bc_vs_BW_slope':slope,'linear_fit_intercept_G':intercept,
                   'calculation_based_on':'only this run; NaN when <3 valid pairs'}]).to_csv(
        output_dir/'article_Bc_BW_correlation.csv',index=False,encoding='utf-8-sig')
    if not n: return
    fig,ax=plt.subplots(figsize=(6,5))
    for line in lines:
        part=valid[valid.line_key==line['key']]
        if not part.empty:
            ax.scatter(part.B_W_G,part.B_c_G,label=line['label'],s=30)
    allxy=np.concatenate([valid.B_W_G.to_numpy(),valid.B_c_G.to_numpy()])
    lo=float(np.min(allxy)); hi=float(np.max(allxy))
    if np.isclose(lo,hi): lo-=1;hi+=1
    ax.plot([lo,hi],[lo,hi],':',color='grey', label=r'$B_c = B_W$')
    if np.isfinite(slope):
        xfit=np.linspace(lo,hi,100)
        ax.plot(xfit,slope*xfit+intercept,'-',lw=1.2,
                label=f'Лінійна апроксимація, r = {corr:.3f} (N={n})')
    ax.set(xlabel=r'$B_W$, Гс',ylabel=r'$B_c$, Гс',
           title='Порівняння $B_c$ та $B_W$')
    ax.grid(alpha=.2);ax.legend(fontsize=7)
    _save(fig,output_dir/'article_fig6_BW_vs_Bc.png')


def plot_stokes_V_gradient(output_dir,cut,line,stokes_mapping):
    if stokes_mapping == 'unknown':return
    sd,n,v,_,_=_line_files(output_dir,cut,line)
    if n is None or v is None:return
    xmin=max(np.min(n[0]),np.min(v[0]));xmax=min(np.max(n[0]),np.max(v[0]))
    if xmax-xmin<100:return
    x=np.linspace(xmin,xmax, max(100,min(1000, len(n[0]),len(v[0]))))
    yn=np.interp(x,n[0],n[1]);yv=np.interp(x,v[0],v[1])
    plus,minus=(yn,yv) if stokes_mapping=='n_plus' else (yv,yn)
    I=(plus+minus)/2
    V=(plus-minus)/2
    dIdlambda=np.gradient(I,x/1000.0)
    good=np.isfinite(V)&np.isfinite(dIdlambda)
    scale=np.dot(V[good],dIdlambda[good])/np.dot(dIdlambda[good],dIdlambda[good]) if np.dot(dIdlambda[good],dIdlambda[good])>0 else np.nan
    compare=scale*dIdlambda if np.isfinite(scale) else np.full_like(I,np.nan)
    pd.DataFrame({'offset_from_line_centre_mA':x-line['x0_mA'],
                  'Stokes_I_normalized':I,'Stokes_V_normalized':V,
                  'dI_dlambda_per_A':dIdlambda,'scaled_gradient_for_shape_comparison':compare}).to_csv(
        sd/f'article_Stokes_V_dIdlambda_{line["key"]}.csv',index=False,encoding='utf-8-sig')
    fig,ax=plt.subplots(figsize=(7,4.2))
    ax.plot(x-line['x0_mA'],V,lw=1.2,label='Стокс V = (I+V − I−V)/2')
    ax.plot(x-line['x0_mA'],compare,lw=1.1,ls='--',label=r'$k\,dI/d\lambda$ (лише форма)')
    ax.axhline(0,color='grey',lw=.6)
    ax.set(xlabel='Зміщення від центра лінії, мÅ',ylabel='Нормована поляризація',
           title=f'Стокс V і градієнт інтенсивності: {line["label"]}, розріз {cut}')
    ax.legend(fontsize=8);ax.grid(alpha=.2)
    _save(fig,sd/f'article_fig7_Stokes_V_gradient_{line["key"]}.png')


def create_article_figures(output_dir,cuts,lines,halpha_diagnostic=True,L_step_Mm=1.0,L_zero_cut=0.0,stokes_mapping='unknown'):
    output_dir=Path(output_dir)
    # Table of the ACTUALLY SELECTED lines, with both observed offsets and lab lambdas.
    columns=['key','label','element','multiplet','lambda_A','excitation_eV','g_eff','x0_mA','C','hW_km','hC_km']
    pd.DataFrame(lines)[columns].to_csv(output_dir/'article_selected_spectral_lines.csv',index=False,encoding='utf-8-sig')
    # A spatial dependence requires at least two distinct calibrated cuts.
    calibrated_cuts=[cut for cut in cuts if (output_dir/f'slice_{cut:02d}'/'line_summary.csv').is_file()]
    if len(set(calibrated_cuts)) >= 2:
        if halpha_diagnostic:
            plot_halpha(output_dir,calibrated_cuts,L_step_Mm,L_zero_cut)
        plot_Bc_L(output_dir,lines,L_step_Mm,L_zero_cut)
    plot_BW_vs_Bc(output_dir,lines)
    for cut in cuts:
        sd=output_dir/f'slice_{cut:02d}'
        if not sd.is_dir():continue
        for line in lines:
            plot_profiles_bisectors(output_dir,cut,line,stokes_mapping)
            if stokes_mapping != 'unknown':
                plot_stokes_V_gradient(output_dir,cut,line,stokes_mapping)
        plot_bisectors_comparison(output_dir,cut,lines)
    # Documentation is explicit about what could NOT be inferred from these data.
    (output_dir/'СТАТТЯ_ГРАФІКИ_ТА_ОБМЕЖЕННЯ.txt').write_text('''ПОРІВНЯННЯ ІЗ МЕТОДИКОЮ LOZITSKY ET AL. (ODESA, 2026)
Файли article_fig2..article_fig7 повторюють ТИПИ графіків, а не цифри статті.
Рис. 1 (двовимірна спектрограма) не відновлюється з одновимірних DAT-файлів.
Рис. 2: I0/Icont(Hα) за каліброваною шкалою H₂O, інтерполяція в x=0.
Рис. 3: профілі n/v та бісектори кожної обраної лінії (стаття: приклад Ca I).
Рис. 4: бісектори всіх обраних металевих ліній у кожному розрізі.
Рис. 5: Bc(L) із використанням зазначеної координати L.
Рис. 6: BW проти Bc; Pearson r і нахил рахуються для ПОТОЧНИХ файлів.
Рис. 7: графік Стокса V і dI/dλ формується лише якщо визначено,
    який DAT відповідає I+V, а який I-V. Масштабування градієнта
    призначене ТІЛЬКИ для порівняння форми, не для B вимірювання.
Значення 6.3/11.1 кГс зі статті не нав'язуються новим даним — для їх
обґрунтування потрібна ідентифікація конкретних пар піків і оцінка похибок.
Нова таблиця (25.09.2026): Ti I 6556 та Ti II 6559 додано до довідника,
але вони не аналізувалися в першій статті; методика для них потребує перевірки.
Табличні зсуви від Hα не дорівнюють точно різниці лабораторних довжин хвиль.
Hα використовується як діагностика емісії, H₂O лише для прив'язки.
''',encoding='utf-8')
