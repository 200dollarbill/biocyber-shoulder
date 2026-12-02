program project1;

{$mode objfpc}{$H+}

uses
  {$IFDEF UNIX}
  cthreads,
  {$ENDIF}
  Interfaces, // this includes the LCL widgetset
  SysUtils, Forms, tachartlazaruspkg, Unit1;

{$R *.res}

begin
  // Headless command-line modes run before any form is created. A closed
  // stdout (e.g. piped into head) ends the run quietly instead of exit 217.
  try
    if (ParamCount >= 1) and (ParamStr(1) = '--selftest') then
    begin
      if SelfTest then Halt(0) else Halt(1);
    end;
    if (ParamCount >= 1) and (ParamStr(1) = '--passive') then
      Halt(CliPassive);
    if (ParamCount >= 1) and (ParamStr(1) = '--track') then
      Halt(CliTrack);
    if (ParamCount >= 1) and (ParamStr(1) = '--export') then
      Halt(RunExport);
    if (ParamCount >= 1) and (Copy(ParamStr(1), 1, 2) = '--') then
    begin
      WriteLn(StdErr, 'unknown mode ', ParamStr(1),
        '; use --selftest, --passive, --track or --export');
      Halt(2);
    end;

  except
    on EInOutError do Halt(0);
  end;

  RequireDerivedFormResource:=True;
  Application.Scaled:=True;
  Application.Initialize;
  Application.CreateForm(TForm1, Form1);
  Application.Run;
end.
