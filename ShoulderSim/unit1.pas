unit Unit1;

{ Shoulder joint movement simulation.
  Top section: plain simulation routines (no form access), usable headless.
  Bottom section: TForm1 GUI.
  All internal angles in radians, SI units. }

{$mode objfpc}{$H+}

interface

uses
  Classes, SysUtils, Math, Forms, Controls, Graphics, Dialogs, StdCtrls,
  ExtCtrls, ComCtrls, Grids, TAGraph, TASeries, OpenGLContext, GL, GLU,
  ShoulderData;

const
  G_ACC = 9.81;       // m/s^2
  H_STEP = 0.001;     // RK4 step, s
  SAMPLE_DT = 0.01;   // stored sample interval, s
  BAND_DEG = 0.75;    // RMSE criterion / settling band, deg

type
  TBody = record
    BW, BH, M, Io, MD, MgD: Double;   // MD = M*d_cm, MgD = M*g*d_cm
    LUpper, LFore, LHand: Double;      // m, for rendering
  end;

  TPassive = record
    C, K, Theta0: Double;              // N*m*s/rad, N*m/rad, rad
  end;

  TPassiveResult = record
    T, Theta: TDoubleArray;            // every SAMPLE_DT, s / rad
    OvershootDeg, SettleTime, FinalDeg: Double;
    Crossings: Integer;
    Diverged: Boolean;
  end;

  TAxis = (axSag, axFront);

  TRef = record
    Amp, Offset, Freq, Phase: Double;  // rad, rad, Hz, rad
  end;

  TGains = record
    Kp, Ki, Kd: Double;                // N*m/rad, N*m/(rad*s), N*m*s/rad
  end;

  TAdapt = record
    Enabled: Boolean;
    Mu0Kp, Mu0Ki, Mu0Kd, Tau: Double;  // learning rates, decay time (s)
  end;

  TTrackResult = record
    T, Ref, Theta, Err, Torque, Kp, Ki, Kd: TDoubleArray;  // every SAMPLE_DT
    RMSEDeg, SSRMSEDeg, Ts, PeakTorque, PeakSpeedDeg: Double;
    Settled, Diverged: Boolean;
    FinalGains: TGains;
  end;

  { TForm1 }

  TAxisEdits = record
    Amp, Off, Freq, Phase, Kp, Ki, Kd, C, K, Th0: TEdit;
  end;

  TPlayKind = (pkNone, pkPassive, pkTrack);

  TForm1 = class(TForm)
    procedure FormCreate(Sender: TObject);
  private
    // body
    EdBW, EdBH: TEdit;
    LblBody: TLabel;
    // 3D view
    GL: TOpenGLControl;
    GLReady: Boolean;
    Quad: PGLUquadric;
    ViewMode: Integer;              // 0 sagittal, 1 frontal, 2 3D
    ArmSagDeg, ArmFrontDeg: Double;
    // passive tab
    RgPAxis: TRadioGroup;
    EdPC, EdPK, EdPTh0, EdPRel, EdPDur: TEdit;
    LblPMetrics: TLabel;
    ChPassive: TChart;
    SerPTheta, SerPTh0, SerPThF: TLineSeries;
    // tracking tab
    AxEd: array[TAxis] of TAxisEdits;
    RgMode: TRadioGroup;
    CbAdapt: TCheckBox;
    EdMuKp, EdMuKi, EdMuKd, EdTau, EdTDur: TEdit;
    GrdRes: TStringGrid;
    ChAngle, ChErr, ChTorque, ChXY: TChart;
    SerRef, SerTh, SerErr, SerTq: array[TAxis] of TLineSeries;
    SerXYRef, SerXYTh: TLineSeries;
    ChartPanel: TPanel;
    // trial log
    GrdLog: TStringGrid;
    Log: TTrialLog;
    // runs and playback
    Timer: TTimer;
    PlayKind: TPlayKind;
    PlayIdx: Integer;
    PRes: TPassiveResult;
    TRes: array[TAxis] of TTrackResult;
    TActive: array[TAxis] of Boolean;
    TRunMode: Integer;
    function MakeEdit(AParent: TWinControl; const Cap, Def: string;
      X, Y: Integer; W: Integer = 60; LabelW: Integer = 70): TEdit;
    function MakeButton(AParent: TWinControl; const Cap: string; X, Y: Integer;
      Handler: TNotifyEvent; W: Integer = 80): TButton;
    function MakeChart(AParent: TWinControl; const Title, XT, YT: string): TChart;
    function AddSeries(Ch: TChart; const Title: string; Col: TColor): TLineSeries;
    function ReadEdit(E: TEdit; MinV, MaxV: Double; out V: Double): Boolean;
    function ReadBody(out B: TBody): Boolean;
    procedure UpdateBodyLabel(Sender: TObject);
    procedure BuildTopPanel;
    procedure BuildViewPanel;
    procedure BuildPassiveTab(Tab: TTabSheet);
    procedure BuildTrackTab(Tab: TTabSheet);
    procedure BuildAxisBox(A: TAxis; AParent: TWinControl; X: Integer);
    function HiddenEdit(AParent: TWinControl; const Def: string): TEdit;
    procedure BuildLogTab(Tab: TTabSheet);
    procedure ChartPanelResize(Sender: TObject);
    procedure AddLog(const Kind, Axis, Params, Metrics: string);
    procedure StopPlayback;
    procedure ClearTrackSeries;
    procedure GLPaint(Sender: TObject);
    procedure InitGL;
    procedure DrawArm;
    procedure ViewClick(Sender: TObject);
    procedure PassiveRunClick(Sender: TObject);
    procedure PassiveAxisClick(Sender: TObject);
    procedure TrackRunClick(Sender: TObject);
    procedure StopClick(Sender: TObject);
    procedure SaveTrackClick(Sender: TObject);
    procedure SaveLogClick(Sender: TObject);
    procedure ClearLogClick(Sender: TObject);
    procedure TimerTick(Sender: TObject);
  public
  end;

var
  Form1: TForm1;

function ComputeBody(BW, BHcm: Double): TBody;
function ParseFloatDot(const S: string; out V: Double): Boolean;
function Accel(Th, W, Torque: Double; const B: TBody; const P: TPassive): Double;
procedure RK4Step(var Th, W: Double; Torque: Double; const B: TBody;
  const P: TPassive; Hs: Double);
function RunPassive(const B: TBody; const P: TPassive; ThetaRel, Dur: Double;
  Hs: Double = H_STEP): TPassiveResult;
function MakePassive(C, K, Theta0Deg: Double): TPassive;
function CliPassive: Integer;
function MakeRef(AmpDeg, OffsetDeg, Freq, PhaseDeg: Double): TRef;
function MakeGains(Kp, Ki, Kd: Double): TGains;
function DefaultPassive(A: TAxis): TPassive;
function DefaultRef(A: TAxis): TRef;
function DefaultGains(A: TAxis): TGains;
function RefAt(const R: TRef; t: Double; out dRef: Double): Double;
function RestAngle(const B: TBody; const P: TPassive): Double;
function RunTrack(const B: TBody; const P: TPassive; const R: TRef; G0: TGains;
  const A: TAdapt; Dur: Double): TTrackResult;
function CliTrack: Integer;
function SelfTest: Boolean;
function RunExport: Integer;

implementation

{$R *.lfm}

{ ---------------- Simulation routines ---------------- }

{ Composite rigid rod (simple joint assumption, elbow and wrist locked).
  Each segment is a uniform rod: Ig = m*l^2/12, shifted to the shoulder by
  the parallel-axis theorem: Io,i = Ig + m*d^2, d = shoulder-to-midpoint. }
function ComputeBody(BW, BHcm: Double): TBody;
var
  BH, mU, mF, mH, dU, dF, dH: Double;
begin
  BH := BHcm / 100;
  Result.BW := BW;
  Result.BH := BHcm;
  mU := BW * PCT_M_UPPER / 100;
  mF := BW * PCT_M_FORE / 100;
  mH := BW * PCT_M_HAND / 100;
  Result.LUpper := BH * PCT_L_UPPER / 100;
  Result.LFore := BH * PCT_L_FORE / 100;
  Result.LHand := BH * PCT_L_HAND / 100;
  dU := Result.LUpper / 2;
  dF := Result.LUpper + Result.LFore / 2;
  dH := Result.LUpper + Result.LFore + Result.LHand / 2;
  Result.M := mU + mF + mH;
  Result.Io := mU * Sqr(Result.LUpper) / 12 + mU * Sqr(dU)
             + mF * Sqr(Result.LFore) / 12 + mF * Sqr(dF)
             + mH * Sqr(Result.LHand) / 12 + mH * Sqr(dH);
  Result.MD := mU * dU + mF * dF + mH * dH;
  Result.MgD := Result.MD * G_ACC;
end;

{ Parses a number with '.' or ',' as decimal separator, independent of the
  system locale. NaN and +-Inf are rejected. }
function ParseFloatDot(const S: string; out V: Double): Boolean;
var
  FS: TFormatSettings;
  T: string;
begin
  FS := DefaultFormatSettings;
  FS.DecimalSeparator := '.';
  FS.ThousandSeparator := #0;
  T := StringReplace(Trim(S), ',', '.', [rfReplaceAll]);
  Result := (T <> '') and TryStrToFloat(T, V, FS) and not IsNan(V) and
    not IsInfinite(V);
  if not Result then V := 0;
end;

function MakePassive(C, K, Theta0Deg: Double): TPassive;
begin
  Result.C := C;
  Result.K := K;
  Result.Theta0 := DegToRad(Theta0Deg);
end;

{ Equation of motion (one axis):
  Io*th'' = tau_act - C*th' - k*(th - th0) - M*g*d_cm*sin(th) }
function Accel(Th, W, Torque: Double; const B: TBody; const P: TPassive): Double;
begin
  Result := (Torque - P.C * W - P.K * (Th - P.Theta0) - B.MgD * Sin(Th)) / B.Io;
end;

{ Classic RK4 on the state (th, w); Torque is held constant over the step. }
procedure RK4Step(var Th, W: Double; Torque: Double; const B: TBody;
  const P: TPassive; Hs: Double);
var
  k1t, k1w, k2t, k2w, k3t, k3w, k4t, k4w: Double;
begin
  k1t := W;
  k1w := Accel(Th, W, Torque, B, P);
  k2t := W + 0.5 * Hs * k1w;
  k2w := Accel(Th + 0.5 * Hs * k1t, W + 0.5 * Hs * k1w, Torque, B, P);
  k3t := W + 0.5 * Hs * k2w;
  k3w := Accel(Th + 0.5 * Hs * k2t, W + 0.5 * Hs * k2w, Torque, B, P);
  k4t := W + Hs * k3w;
  k4w := Accel(Th + Hs * k3t, W + Hs * k3w, Torque, B, P);
  Th := Th + Hs / 6 * (k1t + 2 * k2t + 2 * k3t + k4t);
  W := W + Hs / 6 * (k1w + 2 * k2w + 2 * k3w + k4w);
end;

function IsBad(X: Double): Boolean;
begin
  Result := IsNan(X) or IsInfinite(X);
end;

{ Passive drop test: release at rest from ThetaRel with no active torque. }
function RunPassive(const B: TBody; const P: TPassive; ThetaRel, Dur: Double;
  Hs: Double): TPassiveResult;
var
  N, SE, i, NS, k, LastSign, Sg, FirstTail: Integer;
  Th, W, ThF, S, Dev, Sum: Double;
begin
  Result := Default(TPassiveResult);
  N := Round(Dur / Hs);
  SE := Max(1, Round(SAMPLE_DT / Hs));
  SetLength(Result.T, N div SE + 1);
  SetLength(Result.Theta, N div SE + 1);
  Th := ThetaRel;
  W := 0;
  Result.T[0] := 0;
  Result.Theta[0] := Th;
  NS := 1;
  for i := 1 to N do
  begin
    RK4Step(Th, W, 0, B, P, Hs);
    if IsBad(Th) or IsBad(W) or (Abs(Th) > Pi) then
    begin
      Result.Diverged := True;
      Break;
    end;
    if i mod SE = 0 then
    begin
      Result.T[NS] := i * Hs;
      Result.Theta[NS] := Th;
      Inc(NS);
    end;
  end;
  SetLength(Result.T, NS);
  SetLength(Result.Theta, NS);

  // Final angle: mean over the last 0.5 s of samples.
  FirstTail := Max(0, NS - Round(0.5 / SAMPLE_DT));
  Sum := 0;
  for k := FirstTail to NS - 1 do Sum := Sum + Result.Theta[k];
  ThF := Sum / (NS - FirstTail);
  Result.FinalDeg := RadToDeg(ThF);

  // Overshoot past the final angle, on the far side from the release.
  S := Sign(ThetaRel - ThF);
  Result.OvershootDeg := 0;
  if S <> 0 then
    for k := 0 to NS - 1 do
      Result.OvershootDeg := Max(Result.OvershootDeg,
        RadToDeg(S * (ThF - Result.Theta[k])));

  // Zero crossings of th - thf (ignoring a 0.01 deg dead band) and
  // settling time to within 1 deg of the final angle.
  LastSign := 0;
  Result.Crossings := 0;
  Result.SettleTime := 0;
  for k := 0 to NS - 1 do
  begin
    Dev := RadToDeg(Result.Theta[k] - ThF);
    if Abs(Dev) >= 0.01 then
    begin
      Sg := Sign(Dev);
      if (LastSign <> 0) and (Sg <> LastSign) then Inc(Result.Crossings);
      LastSign := Sg;
    end;
    if Abs(Dev) > 1 then Result.SettleTime := Result.T[k];
  end;
end;

function MakeRef(AmpDeg, OffsetDeg, Freq, PhaseDeg: Double): TRef;
begin
  Result.Amp := DegToRad(AmpDeg);
  Result.Offset := DegToRad(OffsetDeg);
  Result.Freq := Freq;
  Result.Phase := DegToRad(PhaseDeg);
end;

function MakeGains(Kp, Ki, Kd: Double): TGains;
begin
  Result.Kp := Kp;
  Result.Ki := Ki;
  Result.Kd := Kd;
end;

{ Passive parameters identified by the drop-test trials
  (docs/passive-trials.md). }
function DefaultPassive(A: TAxis): TPassive;
begin
  if A = axSag then
    Result := MakePassive(1.2, 1.0, 0)     // rests at 0 deg, zeta ~ 0.35
  else
    Result := MakePassive(4.0, 4.0, 30);   // rests at 10.2 deg, zeta ~ 1.0
end;

{ Spec 3.4 reference defaults. Both start at 0 deg, like the arm. }
function DefaultRef(A: TAxis): TRef;
begin
  if A = axSag then
    Result := MakeRef(30, 0, 0.25, 0)
  else
    Result := MakeRef(10, 0, 0.25, 0);
end;

{ PID gains tuned by the tracking trials (docs/pid-trials.md). }
function DefaultGains(A: TAxis): TGains;
begin
  if A = axSag then
    Result := MakeGains(300, 3000, 5)     // RMSE 0.152 deg, peak 7.6 N*m
  else
    Result := MakeGains(300, 100, 10);    // RMSE 0.313 deg, peak 4.2 N*m
end;

{ th_ref = offset + A*sin(2*pi*f*t + phase), and its analytic derivative. }
function RefAt(const R: TRef; t: Double; out dRef: Double): Double;
var
  Arg: Double;
begin
  Arg := 2 * Pi * R.Freq * t + R.Phase;
  dRef := 2 * Pi * R.Freq * R.Amp * Cos(Arg);
  Result := R.Offset + R.Amp * Sin(Arg);
end;

{ Static rest angle: the root of f(th) = k*(th - th0) + M*g*d*sin(th) that is
  nearest the hanging position. f(0) = -k*th0 and f(th0) = M*g*d*sin(th0) have
  opposite signs for |th0| < pi, so scanning from 0 toward th0 in 0.5 deg steps
  finds the first sign change; bisection then refines it. That first crossing
  has f' > 0, i.e. it is the stable equilibrium. With k = 0 the arm hangs at 0. }
function RestAngle(const B: TBody; const P: TPassive): Double;
var
  Lo, Hi, Mid, Step, FLo, FHi, FMid: Double;
  i, N: Integer;

  function F(Th: Double): Double;
  begin
    Result := P.K * (Th - P.Theta0) + B.MgD * Sin(Th);
  end;

begin
  Result := 0;
  if (P.K <= 0) or (P.Theta0 = 0) then Exit;
  N := Max(1, Ceil(Abs(P.Theta0) / DegToRad(0.5)));
  Step := P.Theta0 / N;
  Lo := 0;
  FLo := F(Lo);
  for i := 1 to N do
  begin
    Hi := i * Step;
    FHi := F(Hi);
    if FHi = 0 then Exit(Hi);
    if Sign(FHi) <> Sign(FLo) then
    begin
      for N := 1 to 60 do
      begin
        Mid := 0.5 * (Lo + Hi);
        FMid := F(Mid);
        if Sign(FMid) = Sign(FLo) then
        begin
          Lo := Mid;
          FLo := FMid;
        end
        else
          Hi := Mid;
      end;
      Exit(0.5 * (Lo + Hi));
    end;
    Lo := Hi;
    FLo := FHi;
  end;
  Result := P.Theta0;   // no crossing (|th0| >= pi with a very stiff spring)
end;

function Clamp(X, Lo, Hi: Double): Double;
begin
  Result := Min(Max(X, Lo), Hi);
end;

{ PID tracking of R on one axis. Starts at rest at th = 0 (arm hanging), for
  both fixed and adaptive gains. The PID torque is
  computed from the state at the start of each step and held over the RK4
  step. Optional online adaptation (MIT rule with d(th)/dp ~ x_p/Io):
  p <- p + mu_p*e*x_p/Io, x = (e, int e, de/dt), mu_p = mu0_p/(1 + t/tau). }
function RunTrack(const B: TBody; const P: TPassive; const R: TRef; G0: TGains;
  const A: TAdapt; Dur: Double): TTrackResult;
var
  N, SE, NS, i, LastOut, Steps: Integer;
  Th, W, t, Rf, dRf, E, dE, IntE, Tq, Decay, SumSq, SumSS: Double;
  G: TGains;
  Errs: TDoubleArray;
begin
  Result := Default(TTrackResult);
  N := Round(Dur / H_STEP);
  SE := Max(1, Round(SAMPLE_DT / H_STEP));
  SetLength(Errs, N);
  with Result do
  begin
    SetLength(T, N div SE + 1);
    SetLength(Ref, N div SE + 1);
    SetLength(Theta, N div SE + 1);
    SetLength(Err, N div SE + 1);
    SetLength(Torque, N div SE + 1);
    SetLength(Kp, N div SE + 1);
    SetLength(Ki, N div SE + 1);
    SetLength(Kd, N div SE + 1);
  end;
  G := G0;
  Th := 0;
  W := 0;
  IntE := 0;
  NS := 0;
  Steps := 0;
  LastOut := -1;
  SumSq := 0;
  for i := 0 to N - 1 do
  begin
    t := i * H_STEP;
    Rf := RefAt(R, t, dRf);
    E := Rf - Th;
    dE := dRf - W;
    IntE := IntE + E * H_STEP;
    Tq := G.Kp * E + G.Ki * IntE + G.Kd * dE;

    if i mod SE = 0 then
    begin
      Result.T[NS] := t;
      Result.Ref[NS] := Rf;
      Result.Theta[NS] := Th;
      Result.Err[NS] := E;
      Result.Torque[NS] := Tq;
      Result.Kp[NS] := G.Kp;
      Result.Ki[NS] := G.Ki;
      Result.Kd[NS] := G.Kd;
      Inc(NS);
    end;

    Errs[i] := E;
    SumSq := SumSq + Sqr(E);
    Inc(Steps);
    if Abs(RadToDeg(E)) > BAND_DEG then LastOut := i;
    Result.PeakTorque := Max(Result.PeakTorque, Abs(Tq));

    RK4Step(Th, W, Tq, B, P, H_STEP);
    if IsBad(Th) or IsBad(W) or (Abs(Th) > Pi) then
    begin
      Result.Diverged := True;
      Break;
    end;

    if A.Enabled then
    begin
      Decay := 1 / (1 + (t + H_STEP) / A.Tau);
      G.Kp := Clamp(G.Kp + A.Mu0Kp * Decay * E * E / B.Io, 0, 1e4);
      G.Ki := Clamp(G.Ki + A.Mu0Ki * Decay * E * IntE / B.Io, 0, 1e4);
      G.Kd := Clamp(G.Kd + A.Mu0Kd * Decay * E * dE / B.Io, 0, 1e4);
    end;
  end;

  with Result do
  begin
    SetLength(T, NS);
    SetLength(Ref, NS);
    SetLength(Theta, NS);
    SetLength(Err, NS);
    SetLength(Torque, NS);
    SetLength(Kp, NS);
    SetLength(Ki, NS);
    SetLength(Kd, NS);
  end;
  Result.FinalGains := G;
  Result.PeakSpeedDeg := RadToDeg(2 * Pi * R.Freq * R.Amp);
  Result.RMSEDeg := RadToDeg(Sqrt(SumSq / Max(1, Steps)));

  // Settling: last step with |e| > band; settled only if it is before the
  // final sample interval and the run did not diverge.
  if LastOut < 0 then
    Result.Ts := 0
  else
    Result.Ts := (LastOut + 1) * H_STEP;
  Result.Settled := (not Result.Diverged) and (Result.Ts < Dur - SAMPLE_DT);
  if Result.Settled then
  begin
    SumSS := 0;
    for i := LastOut + 1 to Steps - 1 do SumSS := SumSS + Sqr(Errs[i]);
    Result.SSRMSEDeg := RadToDeg(Sqrt(SumSS / Max(1, Steps - LastOut - 1)));
  end
  else
  begin
    Result.Ts := Dur;
    Result.SSRMSEDeg := NaN;
  end;
end;

{ ---------------- Command line ---------------- }

var
  CliFS: TFormatSettings;

function F(X: Double; Digits: Integer = 4): string;
begin
  Result := FloatToStrF(X, ffFixed, 15, Digits, CliFS);
end;

function ParamNum(Index: Integer; out V: Double): Boolean;
begin
  Result := (Index <= ParamCount) and ParseFloatDot(ParamStr(Index), V);
end;

function ValidAxis(const S: string): Boolean;
begin
  Result := (S = 'sag') or (S = 'front');
end;

procedure PrintBody(const B: TBody);
begin
  WriteLn('M=', F(B.M), ' Io=', F(B.Io, 5), ' MgD=', F(B.MgD));
end;

{ --passive sag|front C k theta0deg thetaReldeg [T=5] }
function FmtNaN(X: Double; Digits: Integer; const Alt: string): string;
begin
  if IsNan(X) then Result := Alt else Result := F(X, Digits);
end;

{ --track sag|front Kp Ki Kd [A offset f phase] [T=8]
          [--adaptive mu0Kp mu0Ki mu0Kd tau] [--passive-params C k theta0] }
function CliTrack: Integer;
var
  Ax: TAxis;
  Pos: array of Double;
  V, Dur: Double;
  i, j, Every: Integer;
  Ok: Boolean;
  P: TPassive;
  R: TRef;
  Ad: TAdapt;
  B: TBody;
  Res: TTrackResult;
  M: array[0..3] of Double;
begin
  Result := 2;
  Ok := (ParamCount >= 5) and ValidAxis(ParamStr(2));
  if Ok then
  begin
    if ParamStr(2) = 'sag' then Ax := axSag else Ax := axFront;
    P := DefaultPassive(Ax);
    R := DefaultRef(Ax);
    Ad := Default(TAdapt);
    Dur := 8;
    SetLength(Pos, 0);
    i := 3;
    while Ok and (i <= ParamCount) do
    begin
      if ParamStr(i) = '--adaptive' then
      begin
        for j := 0 to 3 do Ok := Ok and ParamNum(i + 1 + j, M[j]);
        Ok := Ok and (M[0] >= 0) and (M[1] >= 0) and (M[2] >= 0) and (M[3] > 0);
        Ad.Enabled := True;
        Ad.Mu0Kp := M[0]; Ad.Mu0Ki := M[1]; Ad.Mu0Kd := M[2]; Ad.Tau := M[3];
        Inc(i, 5);
      end
      else if ParamStr(i) = '--passive-params' then
      begin
        for j := 0 to 2 do Ok := Ok and ParamNum(i + 1 + j, M[j]);
        Ok := Ok and (M[0] >= 0) and (M[1] >= 0);
        P := MakePassive(M[0], M[1], M[2]);
        Inc(i, 4);
      end
      else if ParseFloatDot(ParamStr(i), V) then
      begin
        SetLength(Pos, Length(Pos) + 1);
        Pos[High(Pos)] := V;
        Inc(i);
      end
      else
        Ok := False;
    end;
    Ok := Ok and (Length(Pos) in [3, 4, 7, 8]);
    if Ok then
    begin
      Ok := (Pos[0] >= 0) and (Pos[1] >= 0) and (Pos[2] >= 0);
      if Length(Pos) >= 7 then
      begin
        R := MakeRef(Pos[3], Pos[4], Pos[5], Pos[6]);
        Ok := Ok and (Pos[3] >= 0) and (Pos[5] > 0);
      end;
      if Length(Pos) in [4, 8] then Dur := Pos[High(Pos)];
      Ok := Ok and (Dur >= 0.5) and (Dur <= 60);
    end;
  end;
  if not Ok then
  begin
    WriteLn(StdErr, 'usage: --track sag|front Kp Ki Kd [A offset f phase] [T=8]');
    WriteLn(StdErr, '         [--adaptive mu0Kp mu0Ki mu0Kd tau] [--passive-params C k theta0]');
    WriteLn(StdErr, '  angles in deg, f in Hz (> 0), gains/C/k >= 0, 0.5 <= T <= 60 s, tau > 0');
    Exit;
  end;

  B := ComputeBody(55, 169);
  Res := RunTrack(B, P, R, MakeGains(Pos[0], Pos[1], Pos[2]), Ad, Dur);
  if Ad.Enabled then
    WriteLn('axis=', ParamStr(2), ' mode=adaptive mu0Kp=', F(Ad.Mu0Kp, 6),
      ' mu0Ki=', F(Ad.Mu0Ki, 6), ' mu0Kd=', F(Ad.Mu0Kd, 6), ' tau=', F(Ad.Tau, 2))
  else
    WriteLn('axis=', ParamStr(2), ' mode=pid');
  PrintBody(B);
  WriteLn('C=', F(P.C), ' k=', F(P.K), ' theta0_deg=', F(RadToDeg(P.Theta0), 2));
  WriteLn('Kp=', F(Pos[0]), ' Ki=', F(Pos[1]), ' Kd=', F(Pos[2]), ' T=', F(Dur, 2));
  WriteLn('ref_amp_deg=', F(RadToDeg(R.Amp), 2), ' ref_offset_deg=', F(RadToDeg(R.Offset), 2),
    ' f_hz=', F(R.Freq, 3), ' phase_deg=', F(RadToDeg(R.Phase), 2),
    ' peak_speed_dps=', F(Res.PeakSpeedDeg, 2));
  if Res.Settled then
    WriteLn('rmse_deg=', F(Res.RMSEDeg), ' pass=', Ord(Res.RMSEDeg < BAND_DEG),
      ' ss_rmse_deg=', FmtNaN(Res.SSRMSEDeg, 4, 'n/a'), ' ts_s=', F(Res.Ts, 3),
      ' peak_torque_Nm=', F(Res.PeakTorque, 3), ' diverged=', Ord(Res.Diverged))
  else
    WriteLn('rmse_deg=', F(Res.RMSEDeg), ' pass=', Ord((Res.RMSEDeg < BAND_DEG) and not Res.Diverged),
      ' ss_rmse_deg=n/a ts_s=not_settled',
      ' peak_torque_Nm=', F(Res.PeakTorque, 3), ' diverged=', Ord(Res.Diverged));
  WriteLn('final_Kp=', F(Res.FinalGains.Kp), ' final_Ki=', F(Res.FinalGains.Ki),
    ' final_Kd=', F(Res.FinalGains.Kd));
  WriteLn('t_s,ref_deg,theta_deg,err_deg,torque_Nm');
  Every := Round(0.1 / SAMPLE_DT);
  for i := 0 to High(Res.T) do
    if i mod Every = 0 then
      WriteLn(F(Res.T[i], 2), ',', F(RadToDeg(Res.Ref[i]), 3), ',',
        F(RadToDeg(Res.Theta[i]), 3), ',', F(RadToDeg(Res.Err[i]), 3), ',',
        F(Res.Torque[i], 3));
  Result := 0;
end;

function CliPassive: Integer;
var
  C, K, Th0, ThRel, Dur: Double;
  B: TBody;
  R: TPassiveResult;
  i, Every: Integer;
begin
  Dur := 5;
  if (ParamCount < 6) or (ParamCount > 7) or not ValidAxis(ParamStr(2)) or
     not ParamNum(3, C) or not ParamNum(4, K) or not ParamNum(5, Th0) or
     not ParamNum(6, ThRel) or ((ParamCount >= 7) and not ParamNum(7, Dur)) or
     (C < 0) or (K < 0) or (Abs(ThRel) > 180) or (Abs(Th0) > 180) or
     (Dur < 0.5) or (Dur > 60) then
  begin
    WriteLn(StdErr, 'usage: --passive sag|front C k theta0_deg release_deg [T=5]');
    WriteLn(StdErr, '  C [N*m*s/rad] >= 0, k [N*m/rad] >= 0, |angles| <= 180, 0.5 <= T <= 60 s');
    Exit(2);
  end;
  B := ComputeBody(55, 169);
  R := RunPassive(B, MakePassive(C, K, Th0), DegToRad(ThRel), Dur);
  WriteLn('axis=', ParamStr(2));
  PrintBody(B);
  WriteLn('C=', F(C), ' k=', F(K), ' theta0_deg=', F(Th0, 2),
    ' release_deg=', F(ThRel, 2), ' T=', F(Dur, 2));
  WriteLn('overshoot_deg=', F(R.OvershootDeg, 3), ' crossings=', R.Crossings,
    ' settle_s=', F(R.SettleTime, 2), ' final_deg=', F(R.FinalDeg, 3),
    ' diverged=', Ord(R.Diverged));
  WriteLn('t_s,theta_deg');
  Every := Round(0.05 / SAMPLE_DT);
  for i := 0 to High(R.T) do
    if i mod Every = 0 then
      WriteLn(F(R.T[i], 3), ',', F(RadToDeg(R.Theta[i]), 3));
  Result := 0;
end;

{ ---------------- Self-test ---------------- }

var
  TestPass, TestFail: Integer;

procedure Check(const Name: string; Ok: Boolean; const Detail: string);
begin
  if Ok then
  begin
    Inc(TestPass);
    WriteLn('PASS ', Name);
  end
  else
  begin
    Inc(TestFail);
    WriteLn('FAIL ', Name, ': ', Detail);
  end;
end;

{ Energy drift with C = k = 0, no torque, drop from 60 deg, 5 s. }
function TestEnergyDrift(const B: TBody): Double;
var
  P: TPassive;
  Th, W, E0, E, MinTh: Double;
  i: Integer;
begin
  P := MakePassive(0, 0, 0);
  Th := DegToRad(60);
  W := 0;
  E0 := B.MgD * (1 - Cos(Th));
  Result := 0;
  MinTh := Th;
  for i := 1 to 5000 do
  begin
    RK4Step(Th, W, 0, B, P, H_STEP);
    E := 0.5 * B.Io * Sqr(W) + B.MgD * (1 - Cos(Th));
    Result := Max(Result, Abs(E - E0) / E0);
    MinTh := Min(MinTh, Th);
  end;
  // An undamped swing from +60 deg must reach about -60 deg.
  if MinTh > DegToRad(-59.9) then Result := 1;
end;

{ Mean period from upward zero crossings (linear interpolation), C = 0. }
function TestPeriod(const B: TBody; K: Double): Double;
var
  P: TPassive;
  Th, W, ThPrev, t, tFirst, tLast: Double;
  i, n: Integer;
begin
  P := MakePassive(0, K, 0);
  Th := DegToRad(2);
  W := 0;
  n := 0;
  tFirst := 0;
  tLast := 0;
  for i := 1 to 5000 do
  begin
    ThPrev := Th;
    RK4Step(Th, W, 0, B, P, H_STEP);
    if (ThPrev < 0) and (Th >= 0) then
    begin
      t := (i - 1) * H_STEP + H_STEP * (-ThPrev) / (Th - ThPrev);
      if n = 0 then tFirst := t;
      tLast := t;
      Inc(n);
    end;
  end;
  if n >= 2 then Result := (tLast - tFirst) / (n - 1) else Result := 0;
end;

function NoAdapt: TAdapt;
begin
  Result := Default(TAdapt);
end;

function Adapt(MKp, MKi, MKd, Tau: Double): TAdapt;
begin
  Result.Enabled := True;
  Result.Mu0Kp := MKp;
  Result.Mu0Ki := MKi;
  Result.Mu0Kd := MKd;
  Result.Tau := Tau;
end;

function SelfTest: Boolean;
var
  T1, T2: TTrackResult;
  P: TPassive;
  dR: Double;
  B: TBody;
  V, Tm, Tth, D: Double;
  R, R2: TPassiveResult;
begin
  TestPass := 0;
  TestFail := 0;

  B := ComputeBody(55, 169);
  Check('body_Io', Abs(B.Io - 0.3271) < 1e-3, FloatToStr(B.Io));
  Check('body_MD', Abs(B.MD - 0.7959) < 1e-3, FloatToStr(B.MD));
  Check('body_M', Abs(B.M - 2.75) < 1e-9, FloatToStr(B.M));
  Check('parse_dot', ParseFloatDot('1.5', V) and (Abs(V - 1.5) < 1e-12), FloatToStr(V));
  Check('parse_comma', ParseFloatDot('0,5', V) and (Abs(V - 0.5) < 1e-12), FloatToStr(V));
  Check('parse_bad', not ParseFloatDot('abc', V), '');
  Check('parse_empty', not ParseFloatDot('', V), '');
  Check('parse_nan_inf', not ParseFloatDot('nan', V) and not ParseFloatDot('inf', V) and
    not ParseFloatDot('-Inf', V) and not ParseFloatDot('NaN', V), '');

  // --- dynamics ---
  D := TestEnergyDrift(B);
  Check('energy', D < 1e-6, 'drift ' + FloatToStr(D));
  Tm := TestPeriod(B, 2);
  Tth := 2 * Pi * Sqrt(B.Io / (2 + B.MgD));
  Check('period', (Tm > 0) and (Abs(Tm / Tth - 1) < 0.005),
    Format('measured %.5f expected %.5f', [Tm, Tth]));
  R := RunPassive(B, MakePassive(0.5, 1, 0), DegToRad(60), 5, 0.001);
  R2 := RunPassive(B, MakePassive(0.5, 1, 0), DegToRad(60), 5, 0.0005);
  if (Length(R.Theta) > 0) and (Length(R2.Theta) > 0) then
    D := Abs(R.Theta[High(R.Theta)] - R2.Theta[High(R2.Theta)])
  else
    D := 1;
  Check('halving', D < 1e-6, 'diff ' + FloatToStr(D));

  // --- passive metrics ---
  R := RunPassive(B, MakePassive(0.5, 1, 0), 0, 3);
  Check('passive_still', (Length(R.T) > 0) and (R.OvershootDeg = 0) and
    (R.Crossings = 0) and (R.SettleTime = 0) and not R.Diverged,
    Format('ov %.4f cr %d st %.3f', [R.OvershootDeg, R.Crossings, R.SettleTime]));
  R := RunPassive(B, MakePassive(0.5, 0, 0), DegToRad(60), 8);
  Check('passive_underdamped', (R.Crossings >= 2) and (R.OvershootDeg > 0) and
    (Abs(R.FinalDeg) < 1),
    Format('ov %.3f cr %d final %.3f', [R.OvershootDeg, R.Crossings, R.FinalDeg]));

  // --- tracking ---
  P := MakePassive(0.5, 1, 0);
  V := RefAt(DefaultRef(axSag), 1, dR);
  Check('ref_value', (Abs(V - DegToRad(30)) < 1e-12) and (Abs(dR) < 1e-9),
    Format('%.6f %.6f', [V, dR]));
  T1 := RunTrack(B, P, DefaultRef(axSag), MakeGains(50, 20, 5), NoAdapt, 8);
  T2 := RunTrack(B, P, DefaultRef(axSag), MakeGains(100, 20, 5), NoAdapt, 8);
  Check('track_finite', (Length(T1.T) > 0) and not T1.Diverged and
    not IsNan(T1.RMSEDeg) and (T1.RMSEDeg > 0), FloatToStr(T1.RMSEDeg));
  Check('track_kp_helps', T2.RMSEDeg < T1.RMSEDeg,
    Format('%.4f vs %.4f', [T2.RMSEDeg, T1.RMSEDeg]));
  Check('track_peakspeed', Abs(T1.PeakSpeedDeg - 2 * Pi * 0.25 * 30) < 1e-9,
    FloatToStr(T1.PeakSpeedDeg));
  // 5 deg offset: the reference must not end at 0, where the idle arm hangs
  T1 := RunTrack(B, P, MakeRef(30, 5, 0.25, 0), MakeGains(0, 0, 0), NoAdapt, 8);
  Check('track_unsettled', (Length(T1.T) > 0) and not T1.Settled and
    (T1.Ts = 8) and IsNan(T1.SSRMSEDeg), Format('ts %.3f', [T1.Ts]));
  T1 := RunTrack(B, P, MakeRef(0, 20, 0.25, 0), MakeGains(100, 50, 10), NoAdapt, 8);
  Check('track_hold', T1.Settled and (T1.Ts > 0) and (T1.Ts < 8) and
    (T1.SSRMSEDeg < 0.75), Format('ts %.3f ss %.4f', [T1.Ts, T1.SSRMSEDeg]));
  T1 := RunTrack(B, P, DefaultRef(axSag), MakeGains(50, 20, 5),
    Adapt(1e6, 1e6, 1e6, 100), 8);
  Check('adapt_diverge_clean', T1.Diverged and (Length(T1.T) > 0) and
    not IsNan(T1.Theta[High(T1.Theta)]) and not IsNan(T1.RMSEDeg), '');
  T1 := RunTrack(B, P, DefaultRef(axSag), MakeGains(50, 20, 5),
    Adapt(1, 1, 0.01, 100), 8);
  Check('adapt_kp_grows', not T1.Diverged and (T1.FinalGains.Kp > 50),
    FloatToStr(T1.FinalGains.Kp));
  Check('adapt_clamp', (T1.FinalGains.Kp <= 1e4) and (T1.FinalGains.Ki >= 0) and
    (T1.FinalGains.Kd >= 0), '');

  // tuned default gains meet the RMSE criterion on both axes (docs/pid-trials.md)
  T1 := RunTrack(B, DefaultPassive(axSag), DefaultRef(axSag), DefaultGains(axSag), NoAdapt, 8);
  T2 := RunTrack(B, DefaultPassive(axFront), DefaultRef(axFront), DefaultGains(axFront), NoAdapt, 8);
  Check('defaults_pass', (T1.RMSEDeg < BAND_DEG) and (T2.RMSEDeg < BAND_DEG) and
    not T1.Diverged and not T2.Diverged,
    Format('sag %.4f front %.4f', [T1.RMSEDeg, T2.RMSEDeg]));

  // rest angle for large spring neutral angles: stable root nearest hanging
  V := RadToDeg(RestAngle(B, MakePassive(4, 4, 120)));
  T1 := RunTrack(B, MakePassive(4, 4, 120), MakeRef(0, 0, 0.25, 0), MakeGains(0, 0, 0), NoAdapt, 1);
  Check('rest_large_theta0', (V > 40) and (V < 48) and not T1.Diverged,
    Format('rest %.3f deg diverged %d', [V, Ord(T1.Diverged)]));
  V := RadToDeg(RestAngle(B, MakePassive(0, 0, 90)));
  Check('rest_k0', Abs(V) < 1e-9, Format('rest %.3f deg', [V]));
  V := RadToDeg(RestAngle(B, MakePassive(4, 1, 150)));
  T1 := RunTrack(B, MakePassive(4, 1, 150), MakeRef(0, 0, 0.25, 0), MakeGains(0, 0, 0), NoAdapt, 1);
  Check('rest_k1_150', (V > 0) and (V < 150) and not T1.Diverged,
    Format('rest %.3f deg diverged %d', [V, Ord(T1.Diverged)]));

  // tracking (PID and adaptive) starts at rest at 0 deg, whatever theta0 is
  P := MakePassive(4, 4, 30);
  T1 := RunTrack(B, P, MakeRef(10, 0, 0.25, 90), DefaultGains(axFront), NoAdapt, 3);
  T2 := RunTrack(B, P, MakeRef(10, 0, 0.25, 90), MakeGains(20, 0, 1), Adapt(1, 1, 0.01, 100), 3);
  Check('track_starts_at_zero', (Length(T1.Theta) > 0) and (T1.Theta[0] = 0) and
    (Length(T2.Theta) > 0) and (T2.Theta[0] = 0) and
    (Abs(RadToDeg(T1.Err[0]) - 10) < 1e-9),
    Format('theta0 %.4f / %.4f deg, e0 %.4f deg',
      [RadToDeg(T1.Theta[0]), RadToDeg(T2.Theta[0]), RadToDeg(T1.Err[0])]));

  WriteLn('SELFTEST ', TestPass, ' passed, ', TestFail, ' failed');
  Result := TestFail = 0;
end;

{ ---------------- Report export ---------------- }

{ --export OUTDIR: re-runs every experiment of docs/passive-trials.md and
  docs/pid-trials.md and writes CSV files for the report figures/tables.
  Nothing here changes the simulation; it only calls RunPassive/RunTrack. }

const
  AXNAME: array[TAxis] of string = ('sag', 'front');

procedure SaveLines(const Path: string; SL: TStringList);
begin
  SL.SaveToFile(Path);
  WriteLn(StdErr, 'wrote ', Path, ' (', SL.Count - 1, ' rows)');
end;

function TrackRow(const Res: TTrackResult): string;
begin
  Result := F(Res.RMSEDeg) + ',' + IntToStr(Ord((Res.RMSEDeg < BAND_DEG) and
    not Res.Diverged)) + ',' + FmtNaN(Res.SSRMSEDeg, 4, '') + ',';
  if Res.Settled then Result := Result + F(Res.Ts, 3) else Result := Result + '';
  Result := Result + ',' + F(Res.PeakTorque, 3) + ',' + IntToStr(Ord(Res.Diverged));
end;

procedure ExportTrackSeries(const Path: string; const Res: TTrackResult);
var
  SL: TStringList;
  i: Integer;
begin
  SL := TStringList.Create;
  try
    SL.Add('t_s,ref_deg,theta_deg,err_deg,torque_Nm,Kp,Ki,Kd');
    for i := 0 to High(Res.T) do
      SL.Add(F(Res.T[i], 2) + ',' + F(RadToDeg(Res.Ref[i]), 4) + ',' +
        F(RadToDeg(Res.Theta[i]), 4) + ',' + F(RadToDeg(Res.Err[i]), 4) + ',' +
        F(Res.Torque[i], 4) + ',' + F(Res.Kp[i], 4) + ',' + F(Res.Ki[i], 4) + ',' +
        F(Res.Kd[i], 5));
    SaveLines(Path, SL);
  finally
    SL.Free;
  end;
end;

function RunExport: Integer;
type
  TPTrial = record C, K, Th0, Dur: Double; end;
  TGTrial = record Kp, Ki, Kd: Double; end;
const
  SAG_P: array[0..8] of TPTrial = (
    (C: 1; K: 1; Th0: 0; Dur: 5), (C: 2; K: 1; Th0: 0; Dur: 5),
    (C: 1.5; K: 1; Th0: 0; Dur: 5), (C: 0.5; K: 1; Th0: 0; Dur: 8),
    (C: 1.2; K: 1; Th0: 0; Dur: 5), (C: 1.2; K: 3; Th0: 0; Dur: 5),
    (C: 1.2; K: 0.5; Th0: 0; Dur: 5), (C: 1.2; K: 1; Th0: 5; Dur: 5),
    (C: 1.2; K: 1; Th0: 0; Dur: 5));
  FRONT_P: array[0..6] of TPTrial = (
    (C: 1; K: 1; Th0: 0; Dur: 5), (C: 3; K: 1; Th0: 0; Dur: 5),
    (C: 3; K: 3; Th0: 0; Dur: 5), (C: 3; K: 3; Th0: 30; Dur: 5),
    (C: 4; K: 3; Th0: 30; Dur: 5), (C: 4; K: 4; Th0: 30; Dur: 5),
    (C: 4; K: 4; Th0: 30; Dur: 5));
  SAG_G: array[0..13] of TGTrial = (
    (Kp: 50; Ki: 0; Kd: 0), (Kp: 200; Ki: 0; Kd: 0), (Kp: 200; Ki: 0; Kd: 10),
    (Kp: 200; Ki: 500; Kd: 10), (Kp: 200; Ki: 1000; Kd: 10), (Kp: 500; Ki: 1000; Kd: 10),
    (Kp: 500; Ki: 3000; Kd: 10), (Kp: 500; Ki: 3000; Kd: 20), (Kp: 500; Ki: 3000; Kd: 0),
    (Kp: 300; Ki: 3000; Kd: 0), (Kp: 300; Ki: 2000; Kd: 0), (Kp: 500; Ki: 3000; Kd: 5),
    (Kp: 300; Ki: 3000; Kd: 10), (Kp: 300; Ki: 3000; Kd: 5));
  FRONT_G: array[0..13] of TGTrial = (
    (Kp: 50; Ki: 0; Kd: 0), (Kp: 200; Ki: 0; Kd: 0), (Kp: 200; Ki: 0; Kd: 10),
    (Kp: 200; Ki: 100; Kd: 10), (Kp: 400; Ki: 100; Kd: 10), (Kp: 300; Ki: 100; Kd: 10),
    (Kp: 300; Ki: 100; Kd: 5), (Kp: 300; Ki: 100; Kd: 0), (Kp: 300; Ki: 50; Kd: 10),
    (Kp: 250; Ki: 100; Kd: 0), (Kp: 300; Ki: 50; Kd: 0), (Kp: 250; Ki: 100; Kd: 5),
    (Kp: 300; Ki: 0; Kd: 0), (Kp: 300; Ki: 25; Kd: 0));
  FREQS: array[0..4] of Double = (0.1, 0.25, 0.5, 0.75, 1.0);
  MUS: array[0..5] of Double = (0.1, 1, 10, 100, 1000, 10000);
  HS: array[0..6] of Double = (0.0005, 0.001, 0.002, 0.005, 0.01, 0.02, 0.05);
var
  Dir: string;
  B: TBody;
  SL: TStringList;
  Ax: TAxis;
  P: TPassive;
  PR, PRef: TPassiveResult;
  TR, TR0: TTrackResult;
  R, RFast: TRef;
  G: TGains;
  i, j, k, N: Integer;
  Line: string;
  vThF, vKt, vWn, vZeta, vTh, vW, vE0, vE, vDrift: Double;
  Series: array of TPassiveResult;
  Labels: array of string;
  mU, mF, mH, lU, lF, lH, dU, dF, dH, BHm: Double;
  Start: TGains;
begin
  if ParamCount < 2 then
  begin
    WriteLn(StdErr, 'usage: --export OUTDIR');
    Exit(2);
  end;
  if Trim(ParamStr(2)) = '' then
  begin
    WriteLn(StdErr, 'usage: --export OUTDIR (OUTDIR must not be empty)');
    Exit(2);
  end;
  Dir := IncludeTrailingPathDelimiter(ParamStr(2));
  if not ForceDirectories(Dir) then
  begin
    WriteLn(StdErr, 'cannot create ', Dir);
    Exit(2);
  end;
  B := ComputeBody(55, 169);
  SL := TStringList.Create;
  try
    // ---- body.csv: segment table (Table: anthropometric model)
    BHm := 1.69;
    mU := 55 * PCT_M_UPPER / 100; mF := 55 * PCT_M_FORE / 100; mH := 55 * PCT_M_HAND / 100;
    lU := BHm * PCT_L_UPPER / 100; lF := BHm * PCT_L_FORE / 100; lH := BHm * PCT_L_HAND / 100;
    dU := lU / 2; dF := lU + lF / 2; dH := lU + lF + lH / 2;
    SL.Clear;
    SL.Add('segment,mass_pct_BW,length_pct_BH,mass_kg,length_m,d_m,Ig_kgm2,Io_kgm2,m_d_kgm');
    SL.Add('upper_arm,' + F(PCT_M_UPPER, 2) + ',' + F(PCT_L_UPPER, 2) + ',' + F(mU) + ',' +
      F(lU) + ',' + F(dU) + ',' + F(mU * lU * lU / 12, 5) + ',' +
      F(mU * lU * lU / 12 + mU * dU * dU, 5) + ',' + F(mU * dU, 5));
    SL.Add('forearm,' + F(PCT_M_FORE, 2) + ',' + F(PCT_L_FORE, 2) + ',' + F(mF) + ',' +
      F(lF) + ',' + F(dF) + ',' + F(mF * lF * lF / 12, 5) + ',' +
      F(mF * lF * lF / 12 + mF * dF * dF, 5) + ',' + F(mF * dF, 5));
    SL.Add('hand,' + F(PCT_M_HAND, 2) + ',' + F(PCT_L_HAND, 2) + ',' + F(mH) + ',' +
      F(lH) + ',' + F(dH) + ',' + F(mH * lH * lH / 12, 5) + ',' +
      F(mH * lH * lH / 12 + mH * dH * dH, 5) + ',' + F(mH * dH, 5));
    SL.Add('total,,,' + F(B.M) + ',' + F(lU + lF + lH) + ',' + F(B.MD / B.M) + ',,' +
      F(B.Io, 5) + ',' + F(B.MD, 5));
    SaveLines(Dir + 'body.csv', SL);

    // ---- passive trials (summary + every trial's time series)
    for Ax := axSag to axFront do
    begin
      if Ax = axSag then N := Length(SAG_P) else N := Length(FRONT_P);
      SetLength(Series, N);
      SetLength(Labels, N);
      SL.Clear;
      SL.Add('trial,C,k,theta0_deg,T_s,rest_deg,omega_n,zeta,overshoot_deg,crossings,settle_s,final_deg,min_deg,diverged');
      for i := 0 to N - 1 do
      begin
        if Ax = axSag then
          P := MakePassive(SAG_P[i].C, SAG_P[i].K, SAG_P[i].Th0)
        else
          P := MakePassive(FRONT_P[i].C, FRONT_P[i].K, FRONT_P[i].Th0);
        if Ax = axSag then vE := SAG_P[i].Dur else vE := FRONT_P[i].Dur;
        PR := RunPassive(B, P, DegToRad(60), vE);
        Series[i] := PR;
        Labels[i] := 'trial' + IntToStr(i + 1);
        vThF := RestAngle(B, P);
        vKt := P.K + B.MgD * Cos(vThF);
        vWn := Sqrt(vKt / B.Io);
        vZeta := P.C / (2 * Sqrt(vKt * B.Io));
        vTh := 1e9;
        for k := 0 to High(PR.Theta) do vTh := Min(vTh, RadToDeg(PR.Theta[k]));
        SL.Add(IntToStr(i + 1) + ',' + F(P.C, 3) + ',' + F(P.K, 3) + ',' +
          F(RadToDeg(P.Theta0), 2) + ',' + F(vE, 1) + ',' + F(RadToDeg(vThF), 3) + ',' +
          F(vWn, 4) + ',' + F(vZeta, 4) + ',' + F(PR.OvershootDeg, 3) + ',' +
          IntToStr(PR.Crossings) + ',' + F(PR.SettleTime, 2) + ',' + F(PR.FinalDeg, 3) + ',' +
          F(vTh, 3) + ',' + IntToStr(Ord(PR.Diverged)));
      end;
      SaveLines(Dir + 'passive_trials_' + AXNAME[Ax] + '.csv', SL);
      // time series: one column per trial, 5 s (trial 4 of sag is 8 s: truncated)
      SL.Clear;
      Line := 't_s';
      for i := 0 to N - 1 do Line := Line + ',' + Labels[i] + '_deg';
      SL.Add(Line);
      for k := 0 to Round(5 / SAMPLE_DT) do
      begin
        Line := F(k * SAMPLE_DT, 2);
        for i := 0 to N - 1 do
          if k <= High(Series[i].Theta) then
            Line := Line + ',' + F(RadToDeg(Series[i].Theta[k]), 4)
          else
            Line := Line + ',';
        SL.Add(Line);
      end;
      SaveLines(Dir + 'passive_series_' + AXNAME[Ax] + '.csv', SL);
    end;

    // ---- RK4 step-size check on the chosen passive models (release 60 deg, 5 s)
    SL.Clear;
    SL.Add('axis,h_s,final_err_deg,max_err_deg,energy_drift_rel');
    for Ax := axSag to axFront do
    begin
      P := DefaultPassive(Ax);
      PRef := RunPassive(B, P, DegToRad(60), 5, 0.0001);
      for j := 0 to High(HS) do
      begin
        PR := RunPassive(B, P, DegToRad(60), 5, HS[j]);
        vE := 0;
        // compare at equal times (coarse steps store fewer samples)
        for k := 0 to High(PR.Theta) do
        begin
          i := Round(PR.T[k] / SAMPLE_DT);
          if i <= High(PRef.Theta) then
            vE := Max(vE, Abs(RadToDeg(PR.Theta[k] - PRef.Theta[i])));
        end;
        // energy drift: conservative pendulum (C = k = 0), 5 s
        vTh := DegToRad(60); vW := 0;
        vE0 := B.MgD * (1 - Cos(vTh));
        vDrift := 0;
        for k := 1 to Round(5 / HS[j]) do
        begin
          RK4Step(vTh, vW, 0, B, MakePassive(0, 0, 0), HS[j]);
          vDrift := Max(vDrift, Abs(0.5 * B.Io * Sqr(vW) + B.MgD * (1 - Cos(vTh)) - vE0) / vE0);
        end;
        SL.Add(AXNAME[Ax] + ',' + FloatToStrF(HS[j], ffGeneral, 6, 0, CliFS) + ',' +
          FloatToStrF(Abs(RadToDeg(PR.Theta[High(PR.Theta)] - PRef.Theta[High(PRef.Theta)])),
            ffExponent, 4, 2, CliFS) + ',' +
          FloatToStrF(vE, ffExponent, 4, 2, CliFS) + ',' +
          FloatToStrF(vDrift, ffExponent, 4, 2, CliFS));
      end;
    end;
    SaveLines(Dir + 'stepsize.csv', SL);

    // ---- PID manual tuning, default runs, speed sweep, adaptive
    for Ax := axSag to axFront do
    begin
      P := DefaultPassive(Ax);
      R := DefaultRef(Ax);
      SL.Clear;
      SL.Add('trial,Kp,Ki,Kd,rmse_deg,pass,ss_rmse_deg,ts_s,peak_torque_Nm,diverged,rmse_1hz_deg');
      if Ax = axSag then N := Length(SAG_G) else N := Length(FRONT_G);
      for i := 0 to N - 1 do
      begin
        if Ax = axSag then G := MakeGains(SAG_G[i].Kp, SAG_G[i].Ki, SAG_G[i].Kd)
        else G := MakeGains(FRONT_G[i].Kp, FRONT_G[i].Ki, FRONT_G[i].Kd);
        TR := RunTrack(B, P, R, G, NoAdapt, 8);
        // same gains at 1 Hz: the tuning criteria also look at the fastest speed
        RFast := R;
        RFast.Freq := 1.0;
        TR0 := RunTrack(B, P, RFast, G, NoAdapt, 8);
        SL.Add(IntToStr(i + 1) + ',' + F(G.Kp, 1) + ',' + F(G.Ki, 1) + ',' + F(G.Kd, 1) + ',' +
          TrackRow(TR) + ',' + F(TR0.RMSEDeg));
        // keep the P-only baseline series for a before/after figure
        if i = 0 then ExportTrackSeries(Dir + 'track_baseline_' + AXNAME[Ax] + '.csv', TR);
      end;
      SaveLines(Dir + 'pid_trials_' + AXNAME[Ax] + '.csv', SL);

      TR := RunTrack(B, P, R, DefaultGains(Ax), NoAdapt, 8);
      ExportTrackSeries(Dir + 'track_' + AXNAME[Ax] + '.csv', TR);

      SL.Clear;
      SL.Add('f_hz,amp_deg,peak_speed_dps,rmse_deg,pass,ss_rmse_deg,ts_s,peak_torque_Nm,diverged');
      for j := 0 to High(FREQS) do
      begin
        R := DefaultRef(Ax);
        R.Freq := FREQS[j];
        TR := RunTrack(B, P, R, DefaultGains(Ax), NoAdapt, 8);
        SL.Add(F(FREQS[j], 2) + ',' + F(RadToDeg(R.Amp), 1) + ',' + F(TR.PeakSpeedDeg, 2) + ',' +
          TrackRow(TR));
        if j = High(FREQS) then
          ExportTrackSeries(Dir + 'track_fast_' + AXNAME[Ax] + '.csv', TR);
      end;
      SaveLines(Dir + 'speed_' + AXNAME[Ax] + '.csv', SL);

      // adaptive: case a = tuned start, case b = weak start (20/0/1); tau = 100
      R := DefaultRef(Ax);
      SL.Clear;
      SL.Add('case,start_Kp,start_Ki,start_Kd,mu0_Kp,mu0_Ki,mu0_Kd,T_s,final_Kp,final_Ki,final_Kd,' +
        'rmse_deg,pass,ss_rmse_deg,ts_s,peak_torque_Nm,diverged,nonadaptive_rmse_deg');
      for k := 0 to 1 do
      begin
        if k = 0 then Start := DefaultGains(Ax) else Start := MakeGains(20, 0, 1);
        for j := 0 to High(MUS) do
          for N := 0 to 1 do
          begin
            if N = 0 then vE := 8 else vE := 30;
            if (N = 1) and ((k = 0) or (MUS[j] > 100)) then Continue;
            TR0 := RunTrack(B, P, R, Start, NoAdapt, vE);
            TR := RunTrack(B, P, R, Start, Adapt(MUS[j], MUS[j], MUS[j] / 100, 100), vE);
            if k = 0 then Line := 'a' else Line := 'b';
            SL.Add(Line + ',' + F(Start.Kp, 1) + ',' + F(Start.Ki, 1) + ',' + F(Start.Kd, 1) + ',' +
              FloatToStrF(MUS[j], ffGeneral, 6, 0, CliFS) + ',' +
              FloatToStrF(MUS[j], ffGeneral, 6, 0, CliFS) + ',' +
              FloatToStrF(MUS[j] / 100, ffGeneral, 6, 0, CliFS) + ',' + F(vE, 0) + ',' +
              F(TR.FinalGains.Kp) + ',' + F(TR.FinalGains.Ki) + ',' + F(TR.FinalGains.Kd) + ',' +
              TrackRow(TR) + ',' + F(TR0.RMSEDeg));
          end;
      end;
      SaveLines(Dir + 'adapt_' + AXNAME[Ax] + '.csv', SL);

      // gain trajectories for figures: weak start, mu0 = 1/1/0.01 (GUI default)
      // and 100/100/1, 8 s; plus the non-adaptive weak-start run for comparison
      TR := RunTrack(B, P, R, MakeGains(20, 0, 1), Adapt(1, 1, 0.01, 100), 8);
      ExportTrackSeries(Dir + 'adapt_series_mu1_' + AXNAME[Ax] + '.csv', TR);
      TR := RunTrack(B, P, R, MakeGains(20, 0, 1), Adapt(100, 100, 1, 100), 8);
      ExportTrackSeries(Dir + 'adapt_series_mu100_' + AXNAME[Ax] + '.csv', TR);
      TR := RunTrack(B, P, R, MakeGains(20, 0, 1), NoAdapt, 8);
      ExportTrackSeries(Dir + 'adapt_series_none_' + AXNAME[Ax] + '.csv', TR);
    end;
    Result := 0;
  except
    on E: Exception do
    begin
      WriteLn(StdErr, 'export failed: ', E.Message);
      Result := 2;
    end;
  end;
  SL.Free;
end;


{ ================================================================
  GUI
  ================================================================ }

const
  CLR_SAG = clBlue;
  CLR_FRONT = clRed;

function FG(X: Double; Digits: Integer = 3): string;
begin
  Result := FloatToStrF(X, ffFixed, 15, Digits, CliFS);
end;

function TForm1.MakeEdit(AParent: TWinControl; const Cap, Def: string;
  X, Y: Integer; W: Integer; LabelW: Integer): TEdit;
var
  L: TLabel;
begin
  L := TLabel.Create(Self);
  L.Parent := AParent;
  L.Caption := Cap;
  L.Left := X;
  L.Top := Y + 4;
  Result := TEdit.Create(Self);
  Result.Parent := AParent;
  Result.Left := X + LabelW;
  Result.Top := Y;
  Result.Width := W;
  Result.Text := Def;
end;

function TForm1.MakeButton(AParent: TWinControl; const Cap: string; X, Y: Integer;
  Handler: TNotifyEvent; W: Integer): TButton;
begin
  Result := TButton.Create(Self);
  Result.Parent := AParent;
  Result.Caption := Cap;
  Result.Left := X;
  Result.Top := Y;
  Result.Width := W;
  Result.OnClick := Handler;
end;

function TForm1.MakeChart(AParent: TWinControl; const Title, XT, YT: string): TChart;
begin
  Result := TChart.Create(Self);
  Result.Parent := AParent;
  Result.Title.Text.Text := Title;
  Result.Title.Visible := True;
  Result.BottomAxis.Title.Caption := XT;
  Result.BottomAxis.Title.Visible := True;
  Result.LeftAxis.Title.Caption := YT;
  Result.LeftAxis.Title.Visible := True;
  Result.Legend.Visible := True;
end;

function TForm1.AddSeries(Ch: TChart; const Title: string; Col: TColor): TLineSeries;
begin
  Result := TLineSeries.Create(Self);
  Result.Title := Title;
  Result.SeriesColor := Col;
  Ch.AddSeries(Result);
end;

{ Parses an edit ('.' or ',' decimal); marks it red when invalid or out of range. }
function TForm1.ReadEdit(E: TEdit; MinV, MaxV: Double; out V: Double): Boolean;
begin
  Result := ParseFloatDot(E.Text, V) and (V >= MinV) and (V <= MaxV);
  if Result then E.Color := clDefault else E.Color := clRed;
end;

function TForm1.ReadBody(out B: TBody): Boolean;
var
  W, H: Double;
  Ok: Boolean;
begin
  Ok := ReadEdit(EdBW, 1, 300, W);
  Ok := ReadEdit(EdBH, 50, 250, H) and Ok;
  Result := Ok;
  if Ok then B := ComputeBody(W, H);
end;

procedure TForm1.UpdateBodyLabel(Sender: TObject);
var
  B: TBody;
begin
  if ReadBody(B) then
    LblBody.Caption := Format('M = %s kg   Io = %s kg·m²   d_cm = %s m   ' +
      'upper arm %s m, forearm %s m, hand %s m',
      [FG(B.M), FG(B.Io, 4), FG(B.MD / B.M, 4), FG(B.LUpper), FG(B.LFore), FG(B.LHand)])
  else
    LblBody.Caption := 'invalid body weight / height';
end;

procedure TForm1.BuildTopPanel;
var
  P: TPanel;
begin
  P := TPanel.Create(Self);
  P.Parent := Self;
  P.Align := alTop;
  P.Height := 36;
  EdBW := MakeEdit(P, 'BW (kg)', '55', 8, 6);
  EdBH := MakeEdit(P, 'BH (cm)', '169', 150, 6);
  EdBW.OnChange := @UpdateBodyLabel;
  EdBH.OnChange := @UpdateBodyLabel;
  LblBody := TLabel.Create(Self);
  LblBody.Parent := P;
  LblBody.Left := 300;
  LblBody.Top := 10;
end;

procedure TForm1.BuildViewPanel;
var
  P, Btns: TPanel;
begin
  P := TPanel.Create(Self);
  P.Parent := Self;
  P.Align := alRight;
  P.Width := 420;
  Btns := TPanel.Create(Self);
  Btns.Parent := P;
  Btns.Align := alBottom;
  Btns.Height := 36;
  MakeButton(Btns, 'Sagittal view', 8, 5, @ViewClick, 120).Tag := 0;
  MakeButton(Btns, 'Frontal view', 136, 5, @ViewClick, 120).Tag := 1;
  MakeButton(Btns, '3D view', 264, 5, @ViewClick, 120).Tag := 2;
  GL := TOpenGLControl.Create(Self);
  GL.Parent := P;
  GL.Align := alClient;
  GL.OnPaint := @GLPaint;
  ViewMode := 2;
end;

procedure TForm1.BuildPassiveTab(Tab: TTabSheet);
var
  P: TPanel;
begin
  P := TPanel.Create(Self);
  P.Parent := Tab;
  P.Align := alTop;
  P.Height := 120;
  RgPAxis := TRadioGroup.Create(Self);
  RgPAxis.Parent := P;
  RgPAxis.SetBounds(8, 4, 190, 80);
  RgPAxis.Caption := 'Axis';
  RgPAxis.Items.Add('Sagittal (flex/ext)');
  RgPAxis.Items.Add('Frontal (abd/add)');
  RgPAxis.ItemIndex := 0;
  EdPC := MakeEdit(P, 'C (N·m·s/rad)', FG(DefaultPassive(axSag).C, 3), 210, 6, 70, 110);
  EdPK := MakeEdit(P, 'k (N·m/rad)', FG(DefaultPassive(axSag).K, 3), 210, 34, 70, 110);
  EdPTh0 := MakeEdit(P, 'θ0 (°)', FG(RadToDeg(DefaultPassive(axSag).Theta0), 1), 210, 62, 70, 110);
  EdPRel := MakeEdit(P, 'Release (°)', '60', 410, 6, 70, 100);
  EdPDur := MakeEdit(P, 'Duration (s)', '5', 410, 34, 70, 100);
  MakeButton(P, 'Run', 600, 4, @PassiveRunClick);
  MakeButton(P, 'Stop', 600, 34, @StopClick);
  RgPAxis.OnClick := @PassiveAxisClick;
  LblPMetrics := TLabel.Create(Self);
  LblPMetrics.Parent := P;
  LblPMetrics.Left := 8;
  LblPMetrics.Top := 96;
  LblPMetrics.Caption := 'Run a passive drop test.';
  ChPassive := MakeChart(Tab, 'Passive drop test', 't (s)', 'θ (°)');
  ChPassive.Align := alClient;
  SerPTheta := AddSeries(ChPassive, 'θ', clBlue);
  SerPTh0 := AddSeries(ChPassive, 'θ0', clGray);
  SerPThF := AddSeries(ChPassive, 'final θf', clGreen);
end;

{ Reference edits (A, offset, f, phase) are kept but hidden: the GUI always
  tracks the default references; other speeds are run from the CLI. }
function TForm1.HiddenEdit(AParent: TWinControl; const Def: string): TEdit;
begin
  Result := TEdit.Create(Self);
  Result.Parent := AParent;
  Result.Text := Def;
  Result.Visible := False;
end;

procedure TForm1.BuildAxisBox(A: TAxis; AParent: TWinControl; X: Integer);
var
  G: TGroupBox;
  P: TPassive;
  R: TRef;
begin
  G := TGroupBox.Create(Self);
  G.Parent := AParent;
  if A = axSag then G.Caption := 'Sagittal (flexion/extension)'
  else G.Caption := 'Frontal (abduction/adduction)';
  G.SetBounds(X, 4, 270, 112);
  P := DefaultPassive(A);
  R := DefaultRef(A);
  with AxEd[A] do
  begin
    Amp := HiddenEdit(G, FG(RadToDeg(R.Amp), 1));
    Off := HiddenEdit(G, FG(RadToDeg(R.Offset), 1));
    Freq := HiddenEdit(G, FG(R.Freq, 3));
    Phase := HiddenEdit(G, FG(RadToDeg(R.Phase), 1));
    C := MakeEdit(G, 'C', FG(P.C, 3), 6, 4, 60, 50);
    K := MakeEdit(G, 'k', FG(P.K, 3), 6, 32, 60, 50);
    Th0 := MakeEdit(G, 'θ0 (°)', FG(RadToDeg(P.Theta0), 1), 6, 60, 60, 50);
    Kp := MakeEdit(G, 'Kp', FG(DefaultGains(A).Kp, 1), 130, 4, 70, 50);
    Ki := MakeEdit(G, 'Ki', FG(DefaultGains(A).Ki, 1), 130, 32, 70, 50);
    Kd := MakeEdit(G, 'Kd', FG(DefaultGains(A).Kd, 1), 130, 60, 70, 50);
  end;
end;

procedure TForm1.BuildTrackTab(Tab: TTabSheet);
var
  P: TPanel;
  G: TGroupBox;
  A: TAxis;
const
  Rows: array[0..9] of string = ('RMSE (°)', 'RMSE < 0.75°', 'ss-RMSE (°)',
    'Settling ts (s)', 'Peak speed (°/s)', 'Peak torque (N·m)', 'Kp',
    'Ki', 'Kd', 'Status');
var
  i: Integer;
begin
  P := TPanel.Create(Self);
  P.Parent := Tab;
  P.Align := alTop;
  P.Height := 228;
  BuildAxisBox(axSag, P, 4);
  BuildAxisBox(axFront, P, 280);

  RgMode := TRadioGroup.Create(Self);
  RgMode.Parent := P;
  RgMode.SetBounds(4, 120, 270, 50);
  RgMode.Caption := 'Mode';
  RgMode.Columns := 3;
  RgMode.Items.Add('Sagittal');
  RgMode.Items.Add('Frontal');
  RgMode.Items.Add('Both');
  RgMode.ItemIndex := 2;

  G := TGroupBox.Create(Self);
  G.Parent := P;
  G.SetBounds(556, 4, 190, 166);
  G.Caption := 'Adaptive (MIT rule)';
  CbAdapt := TCheckBox.Create(Self);
  CbAdapt.Parent := G;
  CbAdapt.Left := 6;
  CbAdapt.Top := 4;
  CbAdapt.Caption := 'Adapt Kp, Ki, Kd';
  EdMuKp := MakeEdit(G, 'μ0 Kp', '1', 6, 30, 80, 60);
  EdMuKi := MakeEdit(G, 'μ0 Ki', '1', 6, 58, 80, 60);
  EdMuKd := MakeEdit(G, 'μ0 Kd', '0.01', 6, 86, 80, 60);
  EdTau := MakeEdit(G, 'τ (s)', '100', 6, 114, 80, 60);

  EdTDur := MakeEdit(P, 'Duration (s)', '8', 280, 126, 60, 90);
  MakeButton(P, 'Run', 280, 180, @TrackRunClick, 60);
  MakeButton(P, 'Stop', 346, 180, @StopClick, 60);
  MakeButton(P, 'Save CSV', 412, 180, @SaveTrackClick, 80);

  GrdRes := TStringGrid.Create(Self);
  GrdRes.Parent := P;
  GrdRes.SetBounds(752, 4, 330, 220);
  GrdRes.ColCount := 3;
  GrdRes.RowCount := Length(Rows) + 1;
  GrdRes.FixedCols := 1;
  GrdRes.FixedRows := 1;
  GrdRes.DefaultRowHeight := 19;
  GrdRes.ColWidths[0] := 130;
  GrdRes.ColWidths[1] := 95;
  GrdRes.ColWidths[2] := 95;
  GrdRes.Cells[0, 0] := 'Metric';
  GrdRes.Cells[1, 0] := 'Sagittal';
  GrdRes.Cells[2, 0] := 'Frontal';
  for i := 0 to High(Rows) do GrdRes.Cells[0, i + 1] := Rows[i];

  ChartPanel := TPanel.Create(Self);
  ChartPanel.Parent := Tab;
  ChartPanel.Align := alClient;
  ChartPanel.OnResize := @ChartPanelResize;
  ChAngle := MakeChart(ChartPanel, 'Joint angle', 't (s)', 'θ (°)');
  ChErr := MakeChart(ChartPanel, 'Error', 't (s)', 'e (°)');
  ChTorque := MakeChart(ChartPanel, 'Active torque', 't (s)', 'τ (N·m)');
  ChXY := MakeChart(ChartPanel, 'Frontal vs sagittal', 'sagittal θ (°)', 'frontal θ (°)');
  for A := Low(TAxis) to High(TAxis) do
  begin
    if A = axSag then
    begin
      SerRef[A] := AddSeries(ChAngle, 'sag target', clNavy);
      SerTh[A] := AddSeries(ChAngle, 'sag realised', CLR_SAG);
      SerErr[A] := AddSeries(ChErr, 'sag', CLR_SAG);
      SerTq[A] := AddSeries(ChTorque, 'sag', CLR_SAG);
    end
    else
    begin
      SerRef[A] := AddSeries(ChAngle, 'front target', clMaroon);
      SerTh[A] := AddSeries(ChAngle, 'front realised', CLR_FRONT);
      SerErr[A] := AddSeries(ChErr, 'front', CLR_FRONT);
      SerTq[A] := AddSeries(ChTorque, 'front', CLR_FRONT);
    end;
    SerRef[A].LinePen.Style := psDash;
  end;
  SerXYRef := AddSeries(ChXY, 'target', clGray);
  SerXYTh := AddSeries(ChXY, 'realised', clGreen);
end;

procedure TForm1.ChartPanelResize(Sender: TObject);
var
  W, H: Integer;
begin
  W := ChartPanel.ClientWidth div 2;
  H := ChartPanel.ClientHeight div 2;
  ChAngle.SetBounds(0, 0, W, H);
  ChErr.SetBounds(W, 0, W, H);
  ChTorque.SetBounds(0, H, W, H);
  ChXY.SetBounds(W, H, W, H);
end;

procedure TForm1.BuildLogTab(Tab: TTabSheet);
var
  P: TPanel;
begin
  P := TPanel.Create(Self);
  P.Parent := Tab;
  P.Align := alTop;
  P.Height := 36;
  MakeButton(P, 'Save CSV', 8, 5, @SaveLogClick);
  MakeButton(P, 'Clear', 96, 5, @ClearLogClick);
  GrdLog := TStringGrid.Create(Self);
  GrdLog.Parent := Tab;
  GrdLog.Align := alClient;
  GrdLog.ColCount := 5;
  GrdLog.RowCount := 1;
  GrdLog.FixedCols := 0;
  GrdLog.FixedRows := 1;
  GrdLog.Cells[0, 0] := '#';
  GrdLog.Cells[1, 0] := 'Kind';
  GrdLog.Cells[2, 0] := 'Axis';
  GrdLog.Cells[3, 0] := 'Parameters';
  GrdLog.Cells[4, 0] := 'Metrics';
  GrdLog.ColWidths[0] := 40;
  GrdLog.ColWidths[1] := 70;
  GrdLog.ColWidths[2] := 70;
  GrdLog.ColWidths[3] := 360;
  GrdLog.ColWidths[4] := 420;
end;

procedure TForm1.FormCreate(Sender: TObject);
var
  PC: TPageControl;
  T1, T2, T3: TTabSheet;
begin
  Caption := 'Shoulder Joint Movement Simulation (BW/BH single pendulum, PID)';
  BuildTopPanel;
  BuildViewPanel;
  PC := TPageControl.Create(Self);
  PC.Parent := Self;
  PC.Align := alClient;
  T1 := PC.AddTabSheet;
  T1.Caption := 'Passive test';
  T2 := PC.AddTabSheet;
  T2.Caption := 'Tracking (PID)';
  T3 := PC.AddTabSheet;
  T3.Caption := 'Trial log';
  BuildPassiveTab(T1);
  BuildTrackTab(T2);
  BuildLogTab(T3);
  Timer := TTimer.Create(Self);
  Timer.Enabled := False;
  Timer.Interval := 20;
  Timer.OnTimer := @TimerTick;
  UpdateBodyLabel(nil);
end;

procedure TForm1.AddLog(const Kind, Axis, Params, Metrics: string);
var
  n: Integer;
begin
  n := Length(Log);
  SetLength(Log, n + 1);
  Log[n].Kind := Kind;
  Log[n].Axis := Axis;
  Log[n].Params := Params;
  Log[n].Metrics := Metrics;
  GrdLog.RowCount := n + 2;
  GrdLog.Cells[0, n + 1] := IntToStr(n + 1);
  GrdLog.Cells[1, n + 1] := Kind;
  GrdLog.Cells[2, n + 1] := Axis;
  GrdLog.Cells[3, n + 1] := Params;
  GrdLog.Cells[4, n + 1] := Metrics;
end;

procedure TForm1.StopPlayback;
begin
  Timer.Enabled := False;
  PlayKind := pkNone;
end;

procedure TForm1.StopClick(Sender: TObject);
begin
  StopPlayback;
end;

procedure TForm1.ClearTrackSeries;
var
  A: TAxis;
begin
  for A := Low(TAxis) to High(TAxis) do
  begin
    SerRef[A].Clear;
    SerTh[A].Clear;
    SerErr[A].Clear;
    SerTq[A].Clear;
  end;
  SerXYRef.Clear;
  SerXYTh.Clear;
end;

{ Switching axis loads that axis's default passive parameters. }
procedure TForm1.PassiveAxisClick(Sender: TObject);
var
  P: TPassive;
begin
  if RgPAxis.ItemIndex = 0 then P := DefaultPassive(axSag)
  else P := DefaultPassive(axFront);
  EdPC.Text := FG(P.C, 3);
  EdPK.Text := FG(P.K, 3);
  EdPTh0.Text := FG(RadToDeg(P.Theta0), 1);
end;

procedure TForm1.PassiveRunClick(Sender: TObject);
var
  B: TBody;
  C, K, Th0, Rel, Dur: Double;
  Ok: Boolean;
  AxName: string;
begin
  StopPlayback;
  Ok := ReadBody(B);
  Ok := ReadEdit(EdPC, 0, 1e4, C) and Ok;
  Ok := ReadEdit(EdPK, 0, 1e4, K) and Ok;
  Ok := ReadEdit(EdPTh0, -180, 180, Th0) and Ok;
  Ok := ReadEdit(EdPRel, -170, 170, Rel) and Ok;
  Ok := ReadEdit(EdPDur, 0.5, 60, Dur) and Ok;
  if not Ok then Exit;
  PRes := RunPassive(B, MakePassive(C, K, Th0), DegToRad(Rel), Dur);
  if RgPAxis.ItemIndex = 0 then AxName := 'sag' else AxName := 'front';
  LblPMetrics.Caption := Format('overshoot %s°   crossings %d   settling %s s   ' +
    'final %s°%s', [FG(PRes.OvershootDeg), PRes.Crossings, FG(PRes.SettleTime, 2),
    FG(PRes.FinalDeg), BoolToStr(PRes.Diverged, '   DIVERGED', '')]);
  AddLog('passive', AxName,
    Format('C=%s k=%s th0=%s rel=%s T=%s', [FG(C), FG(K), FG(Th0, 1), FG(Rel, 1), FG(Dur, 1)]),
    Format('overshoot=%s crossings=%d settle=%s final=%s%s', [FG(PRes.OvershootDeg),
      PRes.Crossings, FG(PRes.SettleTime, 2), FG(PRes.FinalDeg),
      BoolToStr(PRes.Diverged, ' DIVERGED', '')]));
  SerPTheta.Clear;
  SerPTh0.Clear;
  SerPThF.Clear;
  SerPTh0.AddXY(0, Th0);
  SerPTh0.AddXY(Dur, Th0);
  SerPThF.AddXY(0, PRes.FinalDeg);
  SerPThF.AddXY(Dur, PRes.FinalDeg);
  ArmSagDeg := 0;
  ArmFrontDeg := 0;
  PlayKind := pkPassive;
  PlayIdx := 0;
  Timer.Enabled := True;
end;

procedure TForm1.TrackRunClick(Sender: TObject);
type
  TAxisVals = record
    Am, Off, Fr, Ph, Kp, Ki, Kd, C, K, Th0: Double;
  end;
var
  B: TBody;
  A: TAxis;
  Ok: Boolean;
  V: array[TAxis] of TAxisVals;
  Dur, M1, M2, M3, Tau: Double;
  Ad: TAdapt;
  Col: Integer;
  St: string;
  E: ^TAxisEdits;
  R: ^TTrackResult;
  Act: array[TAxis] of Boolean;
begin
  // Validate everything first; the previous run's results, mode and playback
  // stay untouched if any field is invalid (Save CSV keeps matching them).
  Ok := ReadBody(B);
  Ok := ReadEdit(EdTDur, 0.5, 60, Dur) and Ok;
  Ad := Default(TAdapt);
  if CbAdapt.Checked then
  begin
    Ok := ReadEdit(EdMuKp, 0, 1e9, M1) and Ok;
    Ok := ReadEdit(EdMuKi, 0, 1e9, M2) and Ok;
    Ok := ReadEdit(EdMuKd, 0, 1e9, M3) and Ok;
    Ok := ReadEdit(EdTau, 1e-6, 1e9, Tau) and Ok;
    Ad.Enabled := True;
    Ad.Mu0Kp := M1; Ad.Mu0Ki := M2; Ad.Mu0Kd := M3; Ad.Tau := Tau;
  end;
  Act[axSag] := RgMode.ItemIndex in [0, 2];
  Act[axFront] := RgMode.ItemIndex in [1, 2];
  for A := Low(TAxis) to High(TAxis) do
    if Act[A] then
    begin
      E := @AxEd[A];
      Ok := ReadEdit(E^.Amp, 0, 90, V[A].Am) and Ok;
      Ok := ReadEdit(E^.Off, -90, 90, V[A].Off) and Ok;
      Ok := ReadEdit(E^.Freq, 0.001, 5, V[A].Fr) and Ok;
      Ok := ReadEdit(E^.Phase, -360, 360, V[A].Ph) and Ok;
      Ok := ReadEdit(E^.Kp, 0, 1e4, V[A].Kp) and Ok;
      Ok := ReadEdit(E^.Ki, 0, 1e4, V[A].Ki) and Ok;
      Ok := ReadEdit(E^.Kd, 0, 1e4, V[A].Kd) and Ok;
      Ok := ReadEdit(E^.C, 0, 1e4, V[A].C) and Ok;
      Ok := ReadEdit(E^.K, 0, 1e4, V[A].K) and Ok;
      Ok := ReadEdit(E^.Th0, -180, 180, V[A].Th0) and Ok;
    end;
  if not Ok then Exit;

  StopPlayback;
  TRunMode := RgMode.ItemIndex;
  TActive := Act;

  for A := Low(TAxis) to High(TAxis) do
  begin
    Col := Ord(A) + 1;
    if not TActive[A] then
    begin
      TRes[A] := Default(TTrackResult);
      GrdRes.Cols[Col].Text := '';
      if A = axSag then GrdRes.Cells[Col, 0] := 'Sagittal'
      else GrdRes.Cells[Col, 0] := 'Frontal';
      Continue;
    end;
    with V[A] do
      TRes[A] := RunTrack(B, MakePassive(C, K, Th0), MakeRef(Am, Off, Fr, Ph),
        MakeGains(Kp, Ki, Kd), Ad, Dur);
    R := @TRes[A];
    GrdRes.Cells[Col, 1] := FG(R^.RMSEDeg, 4);
    if (R^.RMSEDeg < BAND_DEG) and not R^.Diverged then GrdRes.Cells[Col, 2] := 'PASS'
    else GrdRes.Cells[Col, 2] := 'FAIL';
    if R^.Settled then
    begin
      GrdRes.Cells[Col, 3] := FG(R^.SSRMSEDeg, 4);
      GrdRes.Cells[Col, 4] := FG(R^.Ts, 3);
    end
    else
    begin
      GrdRes.Cells[Col, 3] := 'n/a';
      GrdRes.Cells[Col, 4] := 'not settled';
    end;
    GrdRes.Cells[Col, 5] := FG(R^.PeakSpeedDeg, 2);
    GrdRes.Cells[Col, 6] := FG(R^.PeakTorque, 3);
    GrdRes.Cells[Col, 7] := FG(R^.FinalGains.Kp, 3);
    GrdRes.Cells[Col, 8] := FG(R^.FinalGains.Ki, 3);
    GrdRes.Cells[Col, 9] := FG(R^.FinalGains.Kd, 3);
    if R^.Diverged then GrdRes.Cells[Col, 10] := 'DIVERGED'
    else GrdRes.Cells[Col, 10] := 'ok';
    if A = axSag then St := 'sag' else St := 'front';
    with V[A] do
      AddLog(BoolToStr(Ad.Enabled, 'adaptive', 'track'), St,
        Format('A=%s off=%s f=%s ph=%s Kp=%s Ki=%s Kd=%s C=%s k=%s th0=%s T=%s',
          [FG(Am, 1), FG(Off, 1), FG(Fr), FG(Ph, 1), FG(Kp), FG(Ki), FG(Kd),
           FG(C), FG(K), FG(Th0, 1), FG(Dur, 1)]),
        Format('rmse=%s %s ss=%s ts=%s peakTq=%s final Kp/Ki/Kd=%s/%s/%s%s',
          [FG(R^.RMSEDeg, 4), GrdRes.Cells[Col, 2], GrdRes.Cells[Col, 3],
           GrdRes.Cells[Col, 4], FG(R^.PeakTorque), FG(R^.FinalGains.Kp),
           FG(R^.FinalGains.Ki), FG(R^.FinalGains.Kd),
           BoolToStr(R^.Diverged, ' DIVERGED', '')]));
  end;
  ClearTrackSeries;
  ArmSagDeg := 0;
  ArmFrontDeg := 0;
  PlayKind := pkTrack;
  PlayIdx := 0;
  Timer.Enabled := True;
end;

procedure TForm1.TimerTick(Sender: TObject);
var
  n, Steps: Integer;
  A: TAxis;
  Done: Boolean;
begin
  Steps := Max(1, Round(Timer.Interval / 1000 / SAMPLE_DT));
  Done := True;
  for n := 1 to Steps do
  begin
    if PlayKind = pkPassive then
    begin
      if PlayIdx > High(PRes.T) then Break;
      SerPTheta.AddXY(PRes.T[PlayIdx], RadToDeg(PRes.Theta[PlayIdx]));
      if RgPAxis.ItemIndex = 0 then ArmSagDeg := RadToDeg(PRes.Theta[PlayIdx])
      else ArmFrontDeg := RadToDeg(PRes.Theta[PlayIdx]);
      Done := PlayIdx >= High(PRes.T);
    end
    else if PlayKind = pkTrack then
    begin
      Done := True;
      for A := Low(TAxis) to High(TAxis) do
        if TActive[A] and (PlayIdx <= High(TRes[A].T)) then
        begin
          with TRes[A] do
          begin
            SerRef[A].AddXY(T[PlayIdx], RadToDeg(Ref[PlayIdx]));
            SerTh[A].AddXY(T[PlayIdx], RadToDeg(Theta[PlayIdx]));
            SerErr[A].AddXY(T[PlayIdx], RadToDeg(Err[PlayIdx]));
            SerTq[A].AddXY(T[PlayIdx], Torque[PlayIdx]);
            if A = axSag then ArmSagDeg := RadToDeg(Theta[PlayIdx])
            else ArmFrontDeg := RadToDeg(Theta[PlayIdx]);
            // gains as they adapt (constant when adaptation is off)
            GrdRes.Cells[Ord(A) + 1, 7] := FG(Kp[PlayIdx], 3);
            GrdRes.Cells[Ord(A) + 1, 8] := FG(Ki[PlayIdx], 3);
            GrdRes.Cells[Ord(A) + 1, 9] := FG(Kd[PlayIdx], 3);
          end;
          if PlayIdx < High(TRes[A].T) then Done := False
          else
          begin
            GrdRes.Cells[Ord(A) + 1, 7] := FG(TRes[A].FinalGains.Kp, 3);
            GrdRes.Cells[Ord(A) + 1, 8] := FG(TRes[A].FinalGains.Ki, 3);
            GrdRes.Cells[Ord(A) + 1, 9] := FG(TRes[A].FinalGains.Kd, 3);
          end;
        end;
      if TActive[axSag] and TActive[axFront] and
         (PlayIdx <= High(TRes[axSag].T)) and (PlayIdx <= High(TRes[axFront].T)) then
      begin
        SerXYRef.AddXY(RadToDeg(TRes[axSag].Ref[PlayIdx]), RadToDeg(TRes[axFront].Ref[PlayIdx]));
        SerXYTh.AddXY(RadToDeg(TRes[axSag].Theta[PlayIdx]), RadToDeg(TRes[axFront].Theta[PlayIdx]));
      end;
    end
    else
      Break;
    Inc(PlayIdx);
    if Done then Break;
  end;
  GL.Invalidate;
  if Done then StopPlayback;
end;

procedure TForm1.SaveTrackClick(Sender: TObject);
var
  D: TSaveDialog;
  A: TAxis;
  Cols: array of TDoubleArray;
  Header, Nm: string;

  procedure AddCol(const Src: TDoubleArray; ToDeg: Boolean; const Name: string);
  var
    k: Integer;
    X: TDoubleArray;
  begin
    SetLength(X, Length(Src));
    for k := 0 to High(Src) do
      if ToDeg then X[k] := RadToDeg(Src[k]) else X[k] := Src[k];
    SetLength(Cols, Length(Cols) + 1);
    Cols[High(Cols)] := X;
    Header := Header + ',' + Name;
  end;

begin
  if not (TActive[axSag] or TActive[axFront]) then Exit;
  D := TSaveDialog.Create(Self);
  try
    D.Filter := 'CSV|*.csv';
    D.DefaultExt := 'csv';
    D.FileName := 'tracking_run.csv';
    if not D.Execute then Exit;
    SetLength(Cols, 0);
    Header := 't_s';
    if TActive[axSag] then A := axSag else A := axFront;
    SetLength(Cols, 1);
    Cols[0] := TRes[A].T;
    for A := Low(TAxis) to High(TAxis) do
      if TActive[A] then
      begin
        if A = axSag then Nm := 'sag' else Nm := 'front';
        AddCol(TRes[A].Ref, True, Nm + '_ref_deg');
        AddCol(TRes[A].Theta, True, Nm + '_theta_deg');
        AddCol(TRes[A].Err, True, Nm + '_err_deg');
        AddCol(TRes[A].Torque, False, Nm + '_torque_Nm');
      end;
    SaveRunCSV(D.FileName, Header, Cols);
  finally
    D.Free;
  end;
end;

procedure TForm1.SaveLogClick(Sender: TObject);
var
  D: TSaveDialog;
begin
  D := TSaveDialog.Create(Self);
  try
    D.Filter := 'CSV|*.csv';
    D.DefaultExt := 'csv';
    D.FileName := 'trial_log.csv';
    if D.Execute then SaveTrialLogCSV(D.FileName, Log);
  finally
    D.Free;
  end;
end;

procedure TForm1.ClearLogClick(Sender: TObject);
begin
  SetLength(Log, 0);
  GrdLog.RowCount := 1;
end;

procedure TForm1.ViewClick(Sender: TObject);
begin
  ViewMode := (Sender as TButton).Tag;
  GL.Invalidate;
end;

{ ---------------- OpenGL ---------------- }

{ Lighting and material values from the senior's program. }
const
  MatSpecular: array[0..3] of GLfloat = (8.0, 8.0, 1.0, 0.0);
  MatMatte: array[0..3] of GLfloat = (0, 0, 0, 1);
  MatShininess: GLfloat = 40.0;
  LightPos: array[0..3] of GLfloat = (120.6, 14.0, 41.0, 10.7);
  CM_TO_SCENE = 0.1;   // the arm is modelled in cm; scene units are 10 per metre

procedure TForm1.InitGL;
begin
  glShadeModel(GL_SMOOTH);
  glClearDepth(1.0);
  glEnable(GL_DEPTH_TEST);
  glDepthFunc(GL_LEQUAL);
  glHint(GL_PERSPECTIVE_CORRECTION_HINT, GL_NICEST);
  glMaterialfv(GL_FRONT_AND_BACK, GL_SPECULAR, @MatSpecular);
  glMaterialfv(GL_FRONT_AND_BACK, GL_SHININESS, @MatShininess);
  glLightfv(GL_LIGHT3, GL_SPECULAR, @MatSpecular);
  glEnable(GL_LIGHTING);
  glEnable(GL_LIGHT0);
  glEnable(GL_LIGHT1);
  glEnable(GL_LIGHT2);
  glEnable(GL_LIGHT3);
  glEnable(GL_COLOR_MATERIAL);
  glColorMaterial(GL_FRONT_AND_BACK, GL_AMBIENT_AND_DIFFUSE);
  glEnable(GL_NORMALIZE);
  Quad := gluNewQuadric();
  gluQuadricNormals(Quad, GLU_SMOOTH);
  GLReady := True;
end;

{ Tapered box along +z: half-width W0 at z = 0, W1 at z = L, half-thickness T
  (the senior's palm and thumb plates). }
procedure TaperBox(W0, W1, T, L: Double);
begin
  glBegin(GL_QUADS);
  glNormal3f(0, 0, -1);
  glVertex3f(-W0, T, 0); glVertex3f(W0, T, 0); glVertex3f(W0, -T, 0); glVertex3f(-W0, -T, 0);
  glNormal3f(0, 0, 1);
  glVertex3f(-W1, T, L); glVertex3f(W1, T, L); glVertex3f(W1, -T, L); glVertex3f(-W1, -T, L);
  glNormal3f(-1, 0, 0);
  glVertex3f(-W0, T, 0); glVertex3f(-W0, -T, 0); glVertex3f(-W1, -T, L); glVertex3f(-W1, T, L);
  glNormal3f(1, 0, 0);
  glVertex3f(W0, T, 0); glVertex3f(W0, -T, 0); glVertex3f(W1, -T, L); glVertex3f(W1, T, L);
  glNormal3f(0, 1, 0);
  glVertex3f(-W0, T, 0); glVertex3f(W0, T, 0); glVertex3f(W1, T, L); glVertex3f(-W1, T, L);
  glNormal3f(0, -1, 0);
  glVertex3f(-W0, -T, 0); glVertex3f(W0, -T, 0); glVertex3f(W1, -T, L); glVertex3f(-W1, -T, L);
  glEnd;
end;

{ Segment along -y of length L (scene units), radii R1 -> R2. }
procedure Segment(Q: PGLUquadric; L, R1, R2: Double);
begin
  glPushMatrix;
  glRotatef(90, 1, 0, 0);          // gluCylinder draws along +z; map to -y
  gluCylinder(Q, R1, R2, L, 24, 4);
  glPopMatrix;
end;

{ Arm and hand geometry ported from the senior's render procedure (lengths in
  cm from the anthropometric table, drawn along +z). The senior's unbalanced
  glPushMatrix calls are dropped: they were never popped, so removing them
  leaves every transform unchanged. }
procedure TForm1.DrawArm;
var
  B: TBody;
  UpL, LowL, HandL: Double;
begin
  if not ReadBody(B) then B := ComputeBody(55, 169);
  UpL := B.LUpper * 100;
  LowL := B.LFore * 100;
  HandL := B.LHand * 100;

  // Torso and head (static reference), medial to the right shoulder. Matte, so
  // that the shiny arm stands out in front of them.
  glMaterialfv(GL_FRONT_AND_BACK, GL_SPECULAR, @MatMatte);
  glColor3f(0.55, 0.55, 0.6);
  glPushMatrix;
  glTranslatef(-2.2, 0.6, 0);
  Segment(Quad, 5.5, 1.5, 1.3);
  glPushMatrix;
  glRotatef(-90, 1, 0, 0);                   // normal up, so the cap is lit
  gluDisk(Quad, 0, 1.5, 24, 1);              // torso top cap
  glPopMatrix;
  glTranslatef(0, 1.5, 0);
  gluSphere(Quad, 0.95, 24, 24);
  glPopMatrix;
  glMaterialfv(GL_FRONT_AND_BACK, GL_SPECULAR, @MatSpecular);

  glPushMatrix;
  // Flexion rotates toward +z (anterior), abduction toward +x (lateral).
  glRotatef(-ArmSagDeg, 1, 0, 0);
  glRotatef(ArmFrontDeg, 0, 0, 1);
  glRotatef(90, 1, 0, 0);                  // senior's +z (along the arm) -> -y
  glScalef(CM_TO_SCENE, CM_TO_SCENE, CM_TO_SCENE);

  glColor3f(0.8, 0.8, 0.8);
  gluSphere(Quad, 5.3, 32, 32);             // shoulder joint
  gluCylinder(Quad, 5, 4, UpL, 32, 32);     // upper arm
  glTranslatef(0, 0, UpL);
  gluSphere(Quad, 4.3, 32, 32);             // elbow
  glRotatef(4, 0, 1, 0);
  gluCylinder(Quad, 4, 3, LowL, 32, 32);    // forearm
  glTranslatef(0, 0, LowL);
  gluSphere(Quad, 3, 32, 32);               // wrist
  glRotatef(-3, 0, 1, 0);

  // Hand: palm and thumb plates.
  glTranslatef(0, 0, 1.5);
  glRotatef(90, 0, 0, 1);
  glColor3f(1 / 3, 1 / 3, 1 / 3);
  TaperBox(3, 3 * 1.2, 0.9, HandL);
  glTranslatef(3, 0, 0);
  TaperBox(0, 1.8, 0.9, HandL - 2);

  // Fingers, first segment: middle, pointer, thumb, ring, little.
  glTranslatef(-2, 0, HandL);
  gluCylinder(Quad, 0.5, 0.5, 3, 32, 10);
  gluSphere(Quad, 0.5, 32, 32);
  glTranslatef(1.5, 0, 0);
  gluCylinder(Quad, 0.5, 0.5, 3, 32, 10);
  gluSphere(Quad, 0.3, 32, 32);
  glTranslatef(1.5, 0, -3);
  gluCylinder(Quad, 0.5, 0.5, 2, 32, 10);
  gluSphere(Quad, 0.5, 32, 32);
  glTranslatef(-4.5, 0, 2);
  gluCylinder(Quad, 0.5, 0.5, 3, 32, 10);
  gluSphere(Quad, 0.5, 32, 32);
  glTranslatef(-1.5, 0, 0);
  gluSphere(Quad, 0.5, 32, 32);
  gluCylinder(Quad, 0.5, 0.5, 3, 32, 10);

  // Second segment: little (with tip), ring, middle, pointer, thumb.
  glTranslatef(0, 0, 3);
  gluCylinder(Quad, 0.5, 0.4, 3, 32, 10);
  gluSphere(Quad, 0.4, 32, 32);
  glTranslatef(0, 0, 3);
  gluSphere(Quad, 0.2, 32, 32);
  glTranslatef(0, 0, -3);
  glTranslatef(1.5, 0, 0);
  gluCylinder(Quad, 0.5, 0.4, 3, 32, 10);
  gluSphere(Quad, 0.4, 32, 32);
  glTranslatef(1.5, 0, 0);
  gluCylinder(Quad, 0.5, 0.4, 3, 32, 10);
  gluSphere(Quad, 0.3, 32, 32);
  glTranslatef(1.5, 0, 0);
  gluCylinder(Quad, 0.5, 0.4, 3, 32, 10);
  gluSphere(Quad, 0.3, 32, 32);
  glTranslatef(1.5, 0, -3);
  gluCylinder(Quad, 0.5, 0.4, 3, 32, 10);
  gluSphere(Quad, 0.4, 32, 32);

  // Third segment with tips: pointer, middle, ring.
  glTranslatef(-1.5, 0, 3);
  glTranslatef(0, 0, 3);
  gluCylinder(Quad, 0.4, 0.3, 2, 32, 10);
  gluSphere(Quad, 0.3, 32, 32);
  glTranslatef(0, 0, 2);
  gluSphere(Quad, 0.23, 32, 32);
  glTranslatef(-1.5, 0, -2);
  gluCylinder(Quad, 0.4, 0.3, 2, 32, 10);
  gluSphere(Quad, 0.3, 32, 32);
  glTranslatef(0, 0, 2);
  gluSphere(Quad, 0.23, 32, 32);
  glTranslatef(-1.5, 0, -2);
  gluCylinder(Quad, 0.4, 0.3, 2, 32, 10);
  gluSphere(Quad, 0.3, 32, 32);
  glTranslatef(0, 0, 2);
  gluSphere(Quad, 0.23, 32, 32);
  glPopMatrix;
end;

procedure TForm1.GLPaint(Sender: TObject);
var
  Bg: TColor;
begin
  if not GL.MakeCurrent then Exit;
  if not GLReady then InitGL;
  Bg := ColorToRGB(clBtnFace);             // default Lazarus window colour
  glClearColor(Red(Bg) / 255, Green(Bg) / 255, Blue(Bg) / 255, 1.0);
  glViewport(0, 0, GL.Width, GL.Height);
  glMatrixMode(GL_PROJECTION);
  glLoadIdentity;
  if GL.Height > 0 then gluPerspective(45.0, GL.Width / GL.Height, 1, 100);
  glMatrixMode(GL_MODELVIEW);
  glLoadIdentity;
  glLightfv(GL_LIGHT0, GL_POSITION, @LightPos);   // eye coordinates, as in
  glLightfv(GL_LIGHT1, GL_POSITION, @LightPos);   // the senior's program
  glLightfv(GL_LIGHT2, GL_POSITION, @LightPos);
  glClear(GL_COLOR_BUFFER_BIT or GL_DEPTH_BUFFER_BIT);
  glTranslatef(0, 3, -20);
  case ViewMode of
    0: glRotatef(-90, 0, 1, 0);              // viewer on the lateral side
    1: ;                                      // viewer in front
  else
    begin
      glRotatef(15, 1, 0, 0);
      glRotatef(-40, 0, 1, 0);
    end;
  end;
  DrawArm;
  GL.SwapBuffers;
end;

initialization
  CliFS := DefaultFormatSettings;
  CliFS.DecimalSeparator := '.';
  CliFS.ThousandSeparator := #0;
end.
