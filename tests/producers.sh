#!/bin/sh
# Rebuild the producing program in isolation. A compiler failure, unchanged
# output, digest mismatch alone or an unrelated error cannot pass a test.
set -eu
export LC_ALL=C
bin=$(cd "$1" && pwd)
out=$(cd "$2" && pwd)
shift 2
tmp=$(mktemp -d "${TMPDIR:-/tmp}/thermal-producers.XXXXXXXX")
trap 'rm -rf -- "${tmp:?}"' EXIT
(cd "$out" && "$bin/validate") > "$tmp/good.log"
for fault in slab table3 figure3 pcb-witness pcb-hidden t2 model column input dgrid grid-min figure3-fit table3-full-ols slab-cutoff slab-hidden figure3-nugget \
             pcb-concentric sic-variance gan-replicates gan-hidden fig1-width fig2-regression fig4b-l1 rank table4-cutoff calibration-derivative \
             location sigma bias time power ratio section44-ols e1-budget \
             table4-widths gan-budget-noise pcb-budget-label-axes stage2-curvature figure1-fit figure4a-grid fixed-axes mixture-variance \
             05-leading-axis 05-mc-noise 01-inner-error pcb-zero-steps 16-q-midpoint omega-key share-key mse-label unit-line \
             10-oracle-max 16-ols-order2 16-ols-precision gls-condition-norm projection-mixed key-2 axis-4b tick-4b \
             gls-solve-error block-a-sign fig1-logbase fig2-sites fig3-symbols fig4b-stems \
             pcb-scale mc-slope log-ordinates \
             pcb-p1 fig2-y-base mc-ratio endpoint-slope fig2-duplicate
do
    d="$tmp/$fault"
    mkdir "$d"
    cp "$out"/* "$d/"
    changed="$tmp/bad.f90"
    redraw=no
    src=experiments/experiments.f90
    report=experiments.txt
    check=
    case "$fault" in
      pcb-p1)
        src=src/17_Sec52_Sec54_budget.f90
        sed '/write(.*, 930)/s/qstar, p1, p2/qstar, merge(81.47406_dp,p1,ir==5), p2/' "$src" > "$changed"
        report=17.txt; expect='17 PCB nominal power' ;;
      fig2-y-base)
        src=plots/figures.f90
        sed "/'ln cell count'/s/'ln variance'/'log10 variance'/" "$src" > "$changed"
        report=figures.txt; check=figure2.svg; expect='figure2 y axis value' ;;
      mc-ratio)
        src=src/03_Fig2_variance_scaling.f90
        sed '/ratio simulated\/analytic/s/vmc\/van/merge(1.25_dp,vmc\/van,icase==1)/' "$src" > "$changed"
        report=03.txt; expect='03 figure2 ratio value' ;;
      endpoint-slope)
        src=src/03_Fig2_variance_scaling.f90
        sed '/Supplementary analytic slope/s/, slope$/, slope+1._dp/' "$src" > "$changed"
        report=03.txt; expect='03 supplementary endpoint slope' ;;
      fig2-duplicate)
        src=plots/figures.f90
        sed '/write(.*log-log least-squares slope/{p;s/write(/if(n==2.and.ser==1) write(/;}' "$src" > "$changed"
        report=figures.txt; expect='figures.txt Figure 2, Eq. (45) count' ;;
      pcb-scale)
        src=src/17_Sec52_Sec54_budget.f90
        sed '/write(.*, 930)/s/pcbsig(ir), s, bpd,/pcbsig(ir), 10*s, 10*bpd,/' "$src" > "$changed"
        report=17.txt; expect='sampling PCB independent SD' ;;
      mc-slope)
        src=src/03_Fig2_variance_scaling.f90
        sed '/^  sm =/s/4.0_dp\*sxx-sx\*sx/4.0_dp*sxx+sx*sx/' "$src" > "$changed"
        report=03.txt; redraw=yes; expect='03.txt Figure 2 simulated LSQ slope fitted slope' ;;
      log-ordinates)
        src=plots/figures.f90
        sed 's/nint(yt(i))/nint(-yt(i))/' "$src" > "$changed"
        report=figures.txt; check=figure1.svg; expect='figure1 y tick label value' ;;
      gls-solve-error)
        src=verification/gls_precision.f90
        sed 's/\*inverse_bound\*inf_norm(solve_defect_terms)/*inf_norm(solve_defect_terms)/' "$src" > "$changed"
        report=gls_precision.txt; expect='gls_precision.txt relative solve diagnostic' ;;
      block-a-sign)
        src=src/16_bias_constants.f90
        sed '/! block A:/,/! block B:/s/^    bias = thh-tht$/    bias = tht-thh/' "$src" > "$changed"
        report=16.txt; expect='bias bounds 16 A OLS signed' ;;
      fig1-logbase|fig2-sites|fig3-symbols|fig4b-stems)
        src=plots/figures.f90; report=figures.txt
        case "$fault" in
      fig1-logbase)
        # Leave positions in ln units but use a base-10 formatter for the displayed numbers.
        sed "/p=l+(xt(i)-xmin)\//{n;s/tick(xt(i))/tick(merge(xt(i)\/log(10._dp),xt(i),ylabel=='ln |bias|'))/;}" "$src" > "$changed"
        check=figure1.svg; expect='figure1 x tick label value' ;;
      fig2-sites)
        # A common design conflation: name the cells axis after the individual sites.
        sed "s/'ln cell count'/'ln site count'/" "$src" > "$changed"
        check=figure2.svg; expect='figure2 x axis value' ;;
      fig3-symbols)
        # The legend data-series symbols are placed in reverse order, though their text and the curves are intact.
        sed 's/call mark(u,pos+14,32\._dp,shape)/if(n==3.and.ser>1) then\
    call mark(u,pos+14+merge(231._dp,-231._dp,ser==2),32._dp,shape)\
   else\
    call mark(u,pos+14,32._dp,shape)\
   endif/' "$src" > "$changed"
        check=figure3.svg; expect='figure3 0.25 legend marker count' ;;
      fig4b-stems)
        # Start the six lollipop stems at the lower frame edge instead of the MSE parity line.
        sed 's/call line(u,xx,baseline,xx,yy)/call line(u,xx,bot,xx,yy)/' "$src" > "$changed"
        check=figure4.svg; expect='figure4b stem count' ;;
        esac ;;
      10-oracle-max)
        src=src/10_Table4_PSF.f90
        sed 's/if (kloc > kglob) kglob = kloc/if (kloc < kglob) kglob = kloc/' "$src" > "$changed"
        report=10.txt; expect='bias bounds table4 maximum factor' ;;
      16-ols-order2|16-ols-precision)
        src=src/16_bias_constants.f90
        if test "$fault" = 16-ols-order2; then
          sed '/! block B:/,/! block C:/s/q, hx, hy, 20, xg, wg)/q, hx, hy, 2, [-1._dp\/sqrt(3._dp), 1._dp\/sqrt(3._dp)], [1._dp, 1._dp])/' "$src" > "$changed"
        else
          sed '/! block B:/,/! block C:/s/^  bias = thh-tht$/  bias = real(thh)-real(tht)/' "$src" > "$changed"
        fi
        report=16.txt; expect='bias bounds 16 OLS quadrature' ;;
      gls-condition-norm)
        src=verification/gls_precision.f90
        sed 's/condition_bound = (1+residue_allowance)\*inf_norm(system)\*inverse_bound/condition_bound = (1+residue_allowance)*inverse_bound/' "$src" > "$changed"
        report=gls_precision.txt; expect='gls_precision.txt condition reference' ;;
      projection-mixed)
        sed 's/hmax = sum(c)$/hmax = sum(c(:3))/' "$src" > "$changed"
        expect='experiments.txt projection reference' ;;
      key-2|axis-4b|tick-4b)
        src=plots/figures.f90
        report=figures.txt; check=figure4.svg
        case "$fault" in
          key-2)
            sed -e "s/buf='Analytical fit to Eq. (45)'/buf='temporary'/" \
                -e "s/buf='Monte Carlo (Park&#8211;Miller)'/buf='Analytical fit to Eq. (45)'/" \
                -e "s/buf='temporary'/buf='Monte Carlo (Park\\&#8211;Miller)'/" "$src" > "$changed"
            check=figure2.svg; expect='figure2 analytical legend value' ;;
          axis-4b)
            sed "s|'GLS / OLS MSE'|'OLS / GLS MSE'|" "$src" > "$changed"
            expect='figure4b MSE axis value' ;;
          tick-4b)
            sed "s@call text(u,l-10,p+6,trim(y_tick),18,'end')@if(ylabel=='GLS / OLS MSE'.and.i==1)y_tick='0.9';call text(u,l-10,p+6,trim(y_tick),18,'end')@" "$src" > "$changed"
            expect='figure4b unit tick value' ;;
        esac ;;
      05-leading-axis)
        src=src/05_Sec43_fixed_budget.f90
        sed 's/hy\*hy\*fyy/hx*hx*fyy/' "$src" > "$changed"
        report=05.txt; expect='bias terms 05 leading axes' ;;
      05-mc-noise)
        src=src/05_Sec43_fixed_budget.f90
        sed 's/vmc = sig2\*noise_sum_squares/vmc = sig2**2*noise_sum_squares/' "$src" > "$changed"
        report=05.txt; expect='bias terms 05 simulation replay' ;;
      01-inner-error)
        src=src/01_Sec41_two_paths.f90
        sed 's/tp\*(steady_error + time_error_max)/tp*steady_error/' "$src" > "$changed"
        report=01.txt; expect='bias terms 01 composed error regression' ;;
      pcb-zero-steps)
        sed '/lo = 1.0_dp/,/mid = (lo+hi)\/2/s/do it = 1, 54/do it = 1, 13/' "$src" > "$changed"
        test "$(grep -c 'do it = 1, 13$' "$changed")" -eq 1
        expect='bias terms root reported bracket' ;;
      16-q-midpoint)
        src=src/16_bias_constants.f90
        # Restrict the order change to the block B call. Leave block A intact.
        sed -e '/^  call qest(.*ms, 1, 0.5_dp,/s/yj, thh)/yj, thh, order=1)/' \
            -e '/^  subroutine qest(/s/yj, thh)/yj, thh, order)/' \
            -e '/^  subroutine qest(/,/^  end subroutine qest/{
s/call gauss_legendre(4, xg, wg)/integer, intent(in), optional :: order\
    integer :: nquad\
    nquad = 4\
    if (present(order)) nquad = order\
    call gauss_legendre(nquad, xg, wg)/
s/do k = 1, 4$/do k = 1, nquad/
s/do l = 1, 4$/do l = 1, nquad/
}' "$src" > "$changed"
        test "$(grep -c 'yj, thh, order=1)' "$changed")" -eq 1
        report=16.txt; expect='bias terms 16 Q quadrature' ;;
      omega-key|share-key|mse-label|unit-line)
        src=plots/figures.f90
        report=figures.txt; check=figure4.svg
        case "$fault" in
          omega-key)
            sed "s/buf='\\&#969;'\\/\\/label(6:)/write(buf,'(\"\\&#969; = \",f4.2)') a((3-ser)*4+1,1)/" "$src" > "$changed"
            check=figure1.svg; expect='figure1 legend value' ;;
          share-key)
            sed -e "/label='Cross-cell share'/s/ser==1/ser==2/" \
                -e "/label='Relative variance'/s/ser==2/ser==1/" "$src" > "$changed"
            expect='figure4a legend value' ;;
          mse-label)
            sed "/write(buf,'(f6.3)') fb(i,2)/s/fb(i,2)/fb(i,3)/" "$src" > "$changed"
            expect='figure4b MSE label value' ;;
          unit-line)
            sed 's/baseline=bot-(1\._dp-ymin)/baseline=bot-(.95_dp-ymin)/' "$src" > "$changed"
            expect='figure4b unit baseline count' ;;
        esac ;;
      location)
        src=src/01_Sec41_two_paths.f90
        sed 's/xobs = 0.5_dp/xobs = 0.0_dp/' "$src" > "$changed"
        report=01.txt; expect='response 01 geometry' ;;
      sigma)
        src=src/04_Sec43_MC_vs_analytic.f90
        sed 's/noise_sd=sigma/noise_sd=sig2/' "$src" > "$changed"
        report=04.txt; expect='response 04 replay' ;;
      bias)
        src=src/05_Sec43_fixed_budget.f90
        sed 's/bias = thh-tht/bias = tht-thh/' "$src" > "$changed"
        report=05.txt; expect='response 05 signed bias' ;;
      time)
        sed '/value_1 = sum/s/r2,1.0_dp,depth/r2,2.0_dp,depth/' "$src" > "$changed"
        expect='response contrast amplitude or time' ;;
      power)
        sed 's/value_10 = sum(k\*contrast)/value_10 = sum(k*contrast)\/2/' "$src" > "$changed"
        expect='response contrast amplitude or time' ;;
      ratio)
        sed 's/ratio = sum(corrected\*\*2)\/sum(ols\*\*2)/ratio = sum(ols**2)\/sum(ols**2)/' "$src" > "$changed"
        expect='response Q OLS ratio' ;;
      section44-ols)
        src=src/06_Sec44_within_cross.f90
        sed 's/^          vco = vco+/          if (val >= min(hx, hy)) vco = vco+/' "$src" > "$changed"
        report=06.txt; expect='06 OLS partition' ;;
      e1-budget)
        src=src/07_Fig3_plateau.f90
        sed 's/msl(2) = 6/msl(2) = 4/' "$src" > "$changed"
        report=07.txt; expect='07 Appendix E.1 design' ;;
      table4-widths)
        src=src/10_Table4_PSF.f90
        sed 's/wn = 2.0_dp\*z/wn = z/' "$src" > "$changed"
        report=10.txt; redraw=yes; expect='10 raw widths' ;;
      gan-budget-noise)
        src=src/11_Sec52_GaN.f90
        sed '/mse = bias\*bias+sigma\*\*2\*s/ s/sigma\*\*2\*s/sigma**4*s/;
             /write(\*, 900) nx, ny, ms, sigma\*\*2\*s/ s/sigma\*\*2\*s/sigma**4*s/' "$src" > "$changed"
        report=11.txt; expect='sampling GaN independent variance bias MSE' ;;
      pcb-budget-label-axes)
        src=src/17_Sec52_Sec54_budget.f90
        sed 's/write(\*, 930) nx, ny/write(*, 930) ny, nx/' "$src" > "$changed"
        report=17.txt; expect='sampling PCB design axes' ;;
      stage2-curvature)
        src=src/17_Sec52_Sec54_budget.f90
        sed '/^  do i = 1, nt$/,$ { /call curvature_bounds.*8\.0_dp, 20, bs, bp/s/8\.0_dp/merge(8.0_dp,6.0_dp,ms == 2)/; }' "$src" > "$changed"
        report=17.txt; expect='sampling fixed F=8 candidate' ;;
      figure1-fit)
        src=plots/figures.f90
        sed '/xx=minval(x)-\.04_dp;yy=maxval(x)+\.04_dp/a\
   if(n==1) intercept=intercept-slope*log(2._dp)
' "$src" > "$changed"
        report=figures.txt; check=figure1.svg; expect='figure1 fitted line endpoints' ;;
      figure4a-grid)
        src=plots/figures.f90
        sed 's/nint(fa(i,1))/nint(fa(i,2))/' "$src" > "$changed"
        report=figures.txt; check=figure4.svg; expect='figure4a x-axis tick label' ;;
      fixed-axes)
        src=analysis/engineering.f90
        sed 's/nx\*m\/=60.or.ny\*m\/=20/nx*m\/=20.or.ny*m\/=60/' "$src" > "$changed"
        report=engineering.txt; expect='fixed array geometry and half-width' ;;
      mixture-variance)
        src=analysis/engineering.f90
        sed 's/mix=(1-eta)\*v+eta\*iid/mix=v+eta*iid/' "$src" > "$changed"
        report=engineering.txt; expect='mixture variance and crossover' ;;
      pcb-concentric)
        src=src/13_Sec54_contrast.f90
        sed 's/prof = concentric_amplitude\*/prof = displaced_amplitude*/' "$src" > "$changed"
        report=13.txt; expect='physical 13 concentric target' ;;
      sic-variance)
        src=src/12_Sec53_SiC_patches.f90
        sed 's/ly, sig2, vinl(ia)/ly, sig2**2, vinl(ia)/' "$src" > "$changed"
        report=12.txt; expect='physical SiC covariance' ;;
      gan-replicates|gan-hidden)
        src=src/11_Sec52_GaN.f90
        sed 's/parameter :: nreal = 5000/parameter :: nreal = 1000/' "$src" > "$tmp/short-stream"
        report=11.txt
        if test "$fault" = gan-hidden; then
          sed "s/replicates:', nreal,/replicates:', 5000,/" "$tmp/short-stream" > "$changed"
          expect='11 independent replay sample moments'
        else
          cp "$tmp/short-stream" "$changed"
          expect='11 replication and seed'
        fi ;;
      fig1-width)
        src=src/02_Fig1_bias_vs_h.f90
        sed 's/wlist(2) = 0.50_dp/wlist(2) = 0.55_dp/' "$src" > "$changed"
        report=02.txt; redraw=yes; check=figure1.csv; expect='figure1 width and grid' ;;
      fig2-regression)
        src=plots/figures.f90
        sed 's/x=log(b(:,1));y=log(b(:,ser+2));shape=0/x=log(b(:,1));y=log(b(:,4));shape=0/' "$src" > "$changed"
        report=figures.txt; check=figure2.svg; expect='figures.txt Figure 2, Eq. (45) fitted slope' ;;
      fig4b-l1)
        src=analysis/analysis.f90
        sed 's/mse_gls\/mse_ols, sum(abs(w))/mse_gls\/mse_ols, sum(w)/' "$src" > "$changed"
        report=analysis.txt; check=figure4b.csv; redraw=yes; expect='figure4b independently refitted absolute weights' ;;
      rank)
        src=src/17_Sec52_Sec54_budget.f90
        sed 's/hws(ib) = 1.0e30_dp/hws(jd) = 1.0e30_dp/' "$src" > "$changed"
        report=17.txt; expect='17 duplicate ranked design' ;;
      table4-cutoff)
        src=src/10_Table4_PSF.f90
        sed 's/z\*kl(ia)\/sqrt(ratio)/z*kl(ia)**2\/sqrt(ratio)/' "$src" > "$changed"
        report=10.txt; redraw=yes; check=table4.csv; expect='table4 adjusted' ;;
      calibration-derivative)
        src=src/14_AppC1_kappa.f90
        sed 's/sharp_rem = 2\*exp/sharp_rem = exp/' "$src" > "$changed"
        report=14.txt; expect='14 sharper allowance' ;;
      slab)
        sed 's/slab(i) = t\*slab_steady-transient/slab(i) = t*slab_steady-0.99_dp*transient/' "$src" > "$changed"
        expect='experiments.txt slab quantitative reference' ;;
      table3|table3-full-ols)
        src=src/09_Table3_benchmark.f90
        report=09.txt; redraw=yes; check=table3.csv
        if test "$fault" = table3; then
          sed "s/'OLS, within-only', 'OLS, full'/'OLS, full', 'OLS, within-only'/" "$src" > "$changed"
          expect='table3.csv method label'
        else
          sed '/vrep = vtrue/a\
  vrep(6) = 1.003_dp*vtrue(6)
' "$src" > "$changed"
          expect='table3 full interval variance'
        fi ;;
      figure3|figure3-nugget)
        src=src/07_Fig3_plateau.f90
        report=07.txt; redraw=yes; check=figure3.svg
        if test "$fault" = figure3; then
          sed 's/llist(2) = 1.00_dp/llist(2) = 0.50_dp/' "$src" > "$changed"
          expect='figure3 design'
        else
          sed 's/lx, hx, unc, corr$/lx, hx, unc, .99_dp*corr+.01_dp*unc/' "$src" > "$changed"
          expect='figure3 correlated variance'
        fi ;;
      pcb-witness|pcb-hidden)
        sed -e 's/g = 7\*(x\*x+y\*y)/g = 14*(x*x+y*y)/' \
            -e 's/weights\*(7\*(xsite\*xsite+ysite\*ysite)/weights*(14*(xsite*xsite+ysite*ysite)/' \
            "$src" > "$tmp/doubled"
        if test "$fault" = pcb-witness; then
          sed 's/null witness, 7(x\^2+y\^2)/null witness, 14(x^2+y^2)/' "$tmp/doubled" > "$changed"
          expect='PCB null witness polynomial label for F=14'
        else
          cp "$tmp/doubled" "$changed"
          expect='PCB null witness coefficients for F=14'
        fi ;;
      t2)
        src=src/08_Table2_coverage.f90
        sed "s/'Correlated, correct'/'temporary'/;s/'Ignore cross-cell'/'Correlated, correct'/;s/'temporary'/'Ignore cross-cell'/" "$src" > "$changed"
        report=08.txt; redraw=yes; check=table2.csv; expect='table2.csv method label' ;;
      model)
        src=src/11_Sec52_GaN.f90
        sed "s/'iid', 'AR(1)'/'AR(1)', 'iid'/" "$src" > "$changed"
        report=11.txt; expect='11 noise model label' ;;
      column)
        src=plots/figures.f90
        sed 's/length_ratio,true_variance,reported_variance/length_ratio,reported_variance,true_variance/' "$src" > "$changed"
        report=figures.txt; check=table4.csv; expect='table4.csv header' ;;
      input)
        src=src/09_Table3_benchmark.f90
        sed 's/950) w(:, 7)/950) -w(:, 7)/' "$src" > "$changed"
        report=09.txt; check=table2_inputs.dat; redraw=yes
        expect='table2_inputs.dat signed global constant moment' ;;
      dgrid)
        src=src/14_AppC1_kappa.f90
        sed 's/920) delta, n/920) delta*0.5_dp, n/' "$src" > "$changed"
        report=14.txt; redraw=yes; expect='14 delta grid' ;;
      grid-min)
        src=src/14_AppC1_kappa.f90
        sed '/llo = lx\*(1.0_dp-delta)/a\
    if (ia==1) llo = llo + 0.001_dp
' "$src" > "$changed"
        report=14.txt; redraw=yes; expect='14 actual grid endpoints and step' ;;
      figure3-fit)
        src=plots/figures.f90
        sed '/xx=minval(x)-\.04_dp;yy=maxval(x)+\.04_dp/a\
   if(n==3.and.ser==3) intercept=intercept-1._dp
' "$src" > "$changed"
        report=figures.txt; check=figure3.svg; expect='figure3 fitted line endpoints/order' ;;
      slab-cutoff|slab-hidden)
        sed 's/do j = 1, image_count/do j = 1, min(image_count,2000)/' "$src" > "$tmp/truncated"
        if test "$fault" = slab-hidden; then
          sed "s/'slab', n, used_pairs, t,/'slab', n, image_count, t,/" "$tmp/truncated" > "$changed"
          expect='experiments.txt slab cutoff steady value'
        else
          cp "$tmp/truncated" "$changed"
          expect='experiments.txt slab design'
        fi ;;
    esac
    if cmp -s "$src" "$changed"; then echo "Unchanged source: $fault" >&2; exit 1; fi
    lib=thermal_numerics
    case "$fault" in gls-condition-norm|gls-solve-error) lib=verification_math ;; esac
    "$@" "$changed" "$bin/$lib.o" -o "$tmp/changed"
    (
      cd "$d"
      "$tmp/changed" > "$report"
      if test "$fault" = input; then "$bin/14" >14.txt; fi
      case "$fault" in input|dgrid|grid-min) "$bin/08" >08.txt ;; esac
      if test "$redraw" = yes; then "$bin/figures" > figures.txt; fi
    )
    if cmp -s "$out/${check:-$report}" "$d/${check:-$report}"; then echo "Unchanged output: $fault" >&2; exit 1; fi
    case "$fault" in
      log-ordinates)
        for file in "$out"/*;do
          name=${file##*/}
          case "$name" in
            figure[123].svg) if cmp -s "$file" "$d/$name";then echo "Unchanged ordinate labels: $name" >&2; exit 1;fi ;;
            *) cmp "$file" "$d/$name" ;;
          esac
        done ;;
      pcb-p1|fig2-y-base|mc-ratio|endpoint-slope|fig2-duplicate|pcb-scale|mc-slope|gls-solve-error|block-a-sign|fig1-logbase|fig2-sites|fig3-symbols|fig4b-stems|10-oracle-max|16-ols-order2|16-ols-precision|gls-condition-norm|projection-mixed|key-2|axis-4b|tick-4b)
        for file in "$out"/*; do
          name=${file##*/}
          if test "$name" != "${check:-$report}"; then cmp "$file" "$d/$name"; fi
        done ;;
      omega-key|share-key|mse-label|unit-line)
        for f in figures.txt figure1.csv figure4a.csv figure4b.csv; do cmp "$out/$f" "$d/$f"; done ;;
      figure1-fit) cmp "$out/figure1.csv" "$d/figure1.csv"; cmp "$out/figures.txt" "$d/figures.txt" ;;
      figure4a-grid) cmp "$out/figure4a.csv" "$d/figure4a.csv"; cmp "$out/figures.txt" "$d/figures.txt" ;;
      table4-widths) cmp "$out/table4.csv" "$d/table4.csv" ;;
      gan-hidden) grep -F 'Monte Carlo replicates:' "$d/11.txt" | grep -q '5000' ;;
      fig2-regression) cmp "$out/figure2.csv" "$d/figure2.csv" ;;
      fig4b-l1) cmp "$out/figure4.svg" "$d/figure4.svg" ;;
      pcb-concentric)
        grep 'power displaced' "$d/13.txt" | sed 's/^.*power displaced//' > "$tmp/after"
        grep 'power displaced' "$out/13.txt" | sed 's/^.*power displaced//' > "$tmp/before"
        test "$(wc -l < "$tmp/after")" -eq 4; cmp "$tmp/before" "$tmp/after" ;;
      table3) grep -q '^"OLS, full",' "$d/table3.csv" ;;
      figure3)
        grep -Fq '&#8467; = 0.50</text>' "$d/figure3.svg"
        grep -Fq 'Figure 3, ell = 0.50,' "$d/figures.txt"
        if grep -Fq 'Figure 3, ell = 1.00,' "$d/figures.txt"; then exit 1; fi ;;
      input) for f in 14.txt 08.txt kappa.dat table2.csv; do cmp "$out/$f" "$d/$f"; done ;;
      figure3-fit) cmp "$out/figure3.csv" "$d/figure3.csv"; cmp "$out/figures.txt" "$d/figures.txt" ;;
      pcb-witness) grep -Fq 'null witness, 14(x^2+y^2)-a-b*x' "$d/experiments.txt" ;;
      pcb-hidden) grep -Fq 'null witness, 7(x^2+y^2)-a-b*x' "$d/experiments.txt" ;;
      slab-hidden) grep -q '^slab 64 4000 ' "$d/experiments.txt" ;;
    esac
    if (cd "$d" && "$bin/validate") > "$tmp/err" 2>&1; then
        echo "Unexpected acceptance of changed $fault producer" >&2; exit 1
    else
        status=$?
        test "$status" = 1 || { cat "$tmp/err" >&2; exit 1; }
    fi
    grep -Fx "FAIL: $expect" "$tmp/err" >/dev/null || { cat "$tmp/err" >&2; exit 1; }
    printf 'Producer %-17s rejected by validator (%s)\n' "$fault" "$expect"
done
