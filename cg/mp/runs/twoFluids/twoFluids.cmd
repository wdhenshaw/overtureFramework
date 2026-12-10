#
# cgmp: solve for INS in TWO DOMAINS 
#
echo to terminal 0
# 
# Usage:
#    cgmp [-noplot] twoFluids -g=<name> -method=[ins|cns] -nu=<> -mu=<> -kappa=<num> -tf=<tFinal> -tp=<tPlot> ...
#           -solver=<yale/best> -ktcFluid=<> -ktcFluid=<> -tz=[poly/trig/none] -bg=<backGroundGrid> ...
#           -nc=<num> degreex=<num> -degreet=<num> -ts=[fe|be|im|pc] -coupled=[0|1]  -mixedInterface=[0|1] ...
#           -go=[run/halt/og]
# 
#  -ktcFluid -ktcSolid : thermal conductivities 
#  -ts = time-stepping-method, be=backward-Euler, fe=forward-Euler, im=implicit-multistep
#  -nc : number of correction steps for implicit predictor-corrector
# 
# 
# NOTES: (see ins/cmd/benard.cmd)
#     - Scaling is MKS -- meters, Kilogram, s, (K)
#     - Coefficient of thermal expansion is 1/T (1/K) = 3.4e-3 (1/K) at 70F, 21C 
#     - nu = 1.5e-5 m^2/s 
#     - Pr =.713 = nu/kappa
#     - Thermal conductivity = .026 (at 20C)
#     - Cp = 1000 J/Kg-K
#     - rho = 1.21 Kg/m^3 at 20C
#     - kappa = k/(rho*Cp) = 2.6e-5 
# 
# Examples:  
#
# --- set default values for parameters ---
# 
$grid="innerOuter2d.hdf"; $method="ins"; $go="halt"; 
$ts="pc";  $numberOfCorrections=1; $coupled=1; $iOmega=1.; $iTol=1.e-3; $dtMax=.1;
$degreeSpace=2; $degreeTime=2; 
$T0=10.; $Twall=10.; $Tbody=0.;
#
$adcBoussinesq=.5; # artificial dissipation coefficient for T
$nu1=.025;                   $nu2=.025; 
$Prandtl1=.72;               $Prandtl2=.72; 
$thermalExpansivity1=3.4e-3; $thermalExpansivity2=3.4e-3; 
$thermalConductivity1=.026;  $thermalConductivity2=.026; # air at 20C 
$kThermal1=-1;               $kThermal2=-1;              # these is set below based on nu and Prandtl
#
$accelerationDueToGravity=9.81; 
#
$u0=0.;  $Tf0=0; # initial velocity and temp in the fluid
# $nu1=.025; $kThermal1=.1; $ktcFluid1=.05; 
# $nu2=.025; $kThermal2=.1; $ktcFluid2=.05;
# $kappa=.04; $ktcSolid=.5; 
$ad2=0; 
$bcTypeFluid="wall"; # [wall|inflow]
$uInflow=0.;             # inflow velocity
$gravity = "0 -$accelerationDueToGravity 0."; 
$solver="best"; $dtMax=.05; $psolver="best"; $pc="ilu"; $ogmgCoarseGridSolver="yale"; $ogmgIlucgFill=20; $ogmgAutoChoose=0;
$rtolp=1.e-5; $atolp=1.e-7; $rtoli=1.e-7; $atoli=1.e-9; 
$fx1=1.; $fx2=2.; 
$flushFrequency=20;
#
# 
$ksp="bcgs"; $pc="bjacobi"; $subksp="preonly"; $subpc="ilu"; $iluLevels=3;
#
# ----------------------------- get command line arguments ---------------------------------------
#  -- first get any commonly used options: (requires the env variable CG to be set)
$getCommonOptions = "$ENV{'CG'}/mp/cmd/getCommonOptions.h";
include $getCommonOptions
#  -- now get additional options: 
GetOptions( "degreex=i"=>\$degreex, "degreet=i"=>\$degreet,"fx1=f"=>\$fx1,"fx2=f"=>\$fx2,"T0=f"=>\$T0,"Twall=f"=>\$Twall,\
            "ad2=i"=>\$ad2, "method=s"=>\$method , "flushFrequency=s"=>\$flushFrequency, "solver=s"=>\$solver, "psolver=s"=>\$psolver,\
            "ogmgAutoChoose=i"=>\$ogmgAutoChoose,  "bcTypeFluid=s"=>\$bcTypeFluid,"uInflow=f"=>\$uInflow,\
            "nu1=f"=>\$nu1, "Prandtl1=f"=>\$Prandtl1, "thermalConductivity1=f"=>\$thermalConductivity1,\
            "nu2=f"=>\$nu2, "Prandtl2=f"=>\$Prandtl2, "thermalConductivity2=f"=>\$thermalConductivity2   );
# -------------------------------------------------------------------------------------------------
$kThermal1=$nu1/$Prandtl1;
$kThermal2=$nu2/$Prandtl2;
# 
$grid
#
# NOTE: these MOVE COMMANDS ARE USED IN adDomain.h and insDomain.h below
# Sinusoid time function:  f(t)=b0*sin(2.*Pi*f0*(t-t0));
# $moveCmds = \
#   "turn on moving grids\n" . \
#   "specify grids to move\n" . \
#   "    matrix motion\n" . \
#   "      translate along a line\n" . \
#   "        point on line: 0 0 0\n" . \
#   "        tangent to line: $tx,$ty,0  \n" . \
#   "        edit time function\n" . \
#   "         sinusoidal function\n" . \
#   "         sinusoid parameters: $amps,1,0 (b0,f0,t0)\n" . \
#   "        done\n" . \
#   "      done\n" . \
#   "      choose grids by share flag\n" . \
#   "         100 \n" . \
#   "   done\n" . \
#   "done";
# 
# ------- specify FIRST fluid domain ----------
$domainName="lowerDomain"; $solverName="lowerFluid"; 
$bc = "all=noSlipWall\n bcNumber3=noSlipWall, mixedDerivative(1.*t+0.*t.n=$Twall)\n bcNumber5=noSlipWall, mixedDerivative(1.*t+0.*t.n=$Tbody)\n bcNumber100=noSlipWall, mixedDerivative(0.*t+1.*t.n=0.)\n bcNumber100=heatFluxInterface";
# try inflow outflow
$halfH=0.2; $cpn=1; 
$bcInflow = "all=noSlipWall\n bcNumber3=noSlipWall, mixedDerivative(1.*t+0.*t.n=1.)\n bcNumber1=inflowWithVelocityGiven, parabolic(d=$halfH, p=1.,u=$uInflow,T=1)\n bcNumber2=outflow, pressure(10.*p+$cpn*p.n=0.)\n bcNumber100=noSlipWall, mixedDerivative(0.*t+1.*t.n=0.)\n bcNumber100=heatFluxInterface";
#
if( $bcTypeFluid eq "inflow" ){ $bc=$bcInflow; }
#
# $bc = "all=slipWall, mixedDerivative(0.*t+1.*t.n=0.)\n bcNumber100=noSlipWall, mixedDerivative(0.*t+1.*t.n=0.)\n bcNumber100=heatFluxInterface";
if( $tz eq "turn off twilight zone" ){$ic = "uniform flow\n p=1., u=$uInflow, T=$Tf0";}
$ktc=$thermalConductivity1; $kThermal=$kThermal1; $thermalExpansivity=$thermalExpansivity1; $nu=$nu1;
$fx=$fx1; $fy=$fx1; $fz=$fx1; $ft=$fx1;
if( $method eq "ins" ){ $cmd = "include $ENV{CG}/mp/cmd/insDomain.h"; }else{ $cmd ="*"; };
$cmd
#
#
# ------- specify SECOND fluid domain ----------
$domainName="upperDomain"; $solverName="upperFluid"; 
$bc = "all=noSlipWall\n bcNumber100=noSlipWall, mixedDerivative(0.*t+1.*t.n=0.)\n bcNumber100=heatFluxInterface";
# try inflow outflow
$halfH=0.2; $cpn=1; 
$bcInflow = "all=noSlipWall\n  bcNumber1=inflowWithVelocityGiven, parabolic(d=$halfH, p=1.,u=$uInflow,T=$Tf0)\n bcNumber2=outflow, pressure(10.*p+$cpn*p.n=0.)\n bcNumber100=noSlipWall, mixedDerivative(0.*t+1.*t.n=0.)\n bcNumber100=heatFluxInterface";
#
if( $bcTypeFluid eq "inflow" ){ $bc=$bcInflow; }
#
# $bc = "all=slipWall, mixedDerivative(0.*t+1.*t.n=0.)\n bcNumber100=noSlipWall, mixedDerivative(0.*t+1.*t.n=0.)\n bcNumber100=heatFluxInterface";
if( $tz eq "turn off twilight zone" ){$ic = "uniform flow\n p=1., u=$uInflow, T=$Tf0";}
$ktc=$thermalConductivity2; $kThermal=$kThermal2; $thermalExpansivity=$thermalExpansivity2; $nu=$nu2;
$fx=$fx1; $fy=$fx1; $fz=$fx1; $ft=$fx1;
if( $method eq "ins" ){ $cmd = "include $ENV{CG}/mp/cmd/insDomain.h"; }else{ $cmd ="*"; };
$cmd
#
# 
continue
#
# -- set parameters for cgmp ---
# 
  final time $tFinal
  times to plot $tPlot
  cfl $cfl
  $ts
  $tz
  debug $debug
  number of PC corrections $numberOfCorrections
  OBPDE:interface tolerance $iTol
  OBPDE:interface omega $iOmega
  OBPDE:solve coupled interface equations $coupled
  OBPDE:use mixed interface conditions $mixedInterface
# 
  show file options
    compressed
      open
       $show
    frequency to flush
      $flushFrequency
    exit
  continue
continue
#
plot:lowerFluid : T
plot:upperFluid : T
contour
  plot contour lines (toggle)
  exit
  plot contour lines (toggle)
  exit
#
echo to terminal 1
$go



 plot:solid : T


      contour
 #min max 0 $Twall
        exit
 #min max 0 $Twall
        exit


  movie mode
  finish
