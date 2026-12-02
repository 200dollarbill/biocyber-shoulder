unit ShoulderData;

{ Data only: anthropometric constants and CSV / trial-log file I/O. }

{$mode objfpc}{$H+}

interface

uses
  Classes, SysUtils;

const
  // Segment mass, % of body weight (Dempster)
  PCT_M_UPPER = 2.8;
  PCT_M_FORE  = 1.6;
  PCT_M_HAND  = 0.6;
  // Segment length, % of body height (assignment table)
  PCT_L_UPPER = 17.20;
  PCT_L_FORE  = 15.70;
  PCT_L_HAND  = 5.75;

type
  TDoubleArray = array of Double;

  TTrialRow = record
    Kind, Axis, Params, Metrics: string;
  end;
  TTrialLog = array of TTrialRow;

procedure SaveTrialLogCSV(const Path: string; const Log: TTrialLog);
procedure SaveRunCSV(const Path: string; const Header: string;
  const Cols: array of TDoubleArray);

implementation

function Quote(const S: string): string;
begin
  Result := '"' + StringReplace(S, '"', '""', [rfReplaceAll]) + '"';
end;

procedure SaveTrialLogCSV(const Path: string; const Log: TTrialLog);
var
  SL: TStringList;
  i: Integer;
begin
  SL := TStringList.Create;
  try
    SL.Add('no,kind,axis,params,metrics');
    for i := 0 to High(Log) do
      SL.Add(IntToStr(i + 1) + ',' + Quote(Log[i].Kind) + ',' +
        Quote(Log[i].Axis) + ',' + Quote(Log[i].Params) + ',' +
        Quote(Log[i].Metrics));
    SL.SaveToFile(Path);
  finally
    SL.Free;
  end;
end;

procedure SaveRunCSV(const Path: string; const Header: string;
  const Cols: array of TDoubleArray);
var
  SL: TStringList;
  FS: TFormatSettings;
  i, c, N: Integer;
  Line: string;
begin
  FS := DefaultFormatSettings;
  FS.DecimalSeparator := '.';
  N := MaxInt;
  for c := 0 to High(Cols) do
    if Length(Cols[c]) < N then N := Length(Cols[c]);
  if Length(Cols) = 0 then N := 0;
  SL := TStringList.Create;
  try
    SL.Add(Header);
    for i := 0 to N - 1 do
    begin
      Line := '';
      for c := 0 to High(Cols) do
      begin
        if c > 0 then Line := Line + ',';
        Line := Line + FormatFloat('0.000000', Cols[c][i], FS);
      end;
      SL.Add(Line);
    end;
    SL.SaveToFile(Path);
  finally
    SL.Free;
  end;
end;

end.
