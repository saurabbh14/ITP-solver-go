package config

import (
	"bufio"
	"fmt"
	"os"
	"strconv"
	"strings"
)

type Frame string

const (
	FrameLab Frame = "Lab"
	FrameKH Frame = "KH"
)

type ITPAt string

const (
	SinglePoint ITPAt = "SinglePoint"
	Scan ITPAt = "Scan"
)

type InputVars string
const (
	RFixVar InputVars = "R_fix"
	ZEffVar InputVars = "Z_eff"
	Alpha2Var InputVars = "alpha_2"
	FrameVar InputVars = "Frame"
	ITPAtVar InputVars = "ITPAt"
	scParamsPathVar InputVars = "scParamsPath"
)

type ITPScan struct {
	RStart float64
	REnd float64
	NR int
	ZEff []float64
	Alpha2 []float64
}

type Config struct {
	RFix    float64 // for SinglePoint ITP
	ZEff    float64
	Alpha2  float64
	Frame	Frame
	ITPAt 	ITPAt
	scParamsPath string
	ScanParams ITPScan
}

func NewConfig() *Config{
	return &Config{
		Frame : FrameLab,
		ITPAt : SinglePoint,
	}
}

// LoadParamIn parses a simple Fortran-style parameter file with four values:
// R_fix, Z_eff, alpha^2 and Frame.
func LoadParamIn(path string) (Config, error) {
	file, err := os.Open(path)
	if err != nil {
		return Config{}, err
	}
	defer file.Close()

	scanner := bufio.NewScanner(file)
	var cfg = NewConfig()
	
    cfg_strconv := func(field string) (float64, error) {
		value, err :=strconv.ParseFloat(field, 64) 
		if err != nil {
			return 0., fmt.Errorf("Got invalid number in input: %v", field)
		}
		return value, err
	}

	cfg_scParams_strconv := func(field string) (float64, error) {
		value, err :=strconv.ParseFloat(field, 64) 
		if err != nil {
			return 0., fmt.Errorf("Got invalid number in scParams file: %v", field)
		}
		return value, err
	}

	cfg_frameGetter := func(field string) (Frame, error) {
		switch field {
			case "Lab", "lab":
				calcMode := FrameLab
				return calcMode, nil
			case "KH", "kh":
				calcMode := FrameKH
				return calcMode, nil
			default:
				return FrameLab, fmt.Errorf("Got %v! The supported calculation frames are %v and %v." +
					"Frame %v is run.", field, FrameLab, FrameKH, FrameLab)
			}
	}

	cfg_ITPAtGetter := func(field string) (ITPAt, error) {
		switch field {
			case "SinglePoint", "singlepoint", "single_point", "single-point", "single point":
				itpAt := SinglePoint
				return itpAt, nil
			case "Scan", "scan":
				itpAt := Scan
				return itpAt, nil
			default:
				return SinglePoint, fmt.Errorf("Got %v! The supported ITP calculation modes are %v and %v." +
					"ITP at %v is run.", field, SinglePoint, Scan, SinglePoint)
			}
	}


	for scanner.Scan() {
		line := strings.TrimSpace(scanner.Text())
		if line == "" || strings.HasPrefix(line, "#") || strings.HasPrefix(line, "!") {
			continue
		}
		fields := strings.Fields(line)
		switch fields[0]{
		case string(RFixVar):
			if fields[1] == "=" || fields[1] == ":" {
				cfg.RFix, _ = cfg_strconv(fields[2]) 
			} else {
				cfg.RFix, _ = cfg_strconv(fields[1]) 
			}
		case string(ZEffVar):
			if fields[1] == "=" || fields[1] == ":" {
				cfg.ZEff, _ = cfg_strconv(fields[2]) 
			} else {
				cfg.ZEff, _ = cfg_strconv(fields[1]) 
			}
		case string(Alpha2Var):
			if fields[1] == "=" || fields[1] == ":" {
				cfg.Alpha2, _ = cfg_strconv(fields[2]) 
			} else {
				cfg.Alpha2, _ = cfg_strconv(fields[1]) 
			}
		case string(FrameVar):
			if fields[1] == "=" || fields[1] == ":" {
				cfg.Frame, _ = cfg_frameGetter(fields[2])
			} else {
				cfg.Frame, _ = cfg_frameGetter(fields[1])
			}
		case string(ITPAtVar):
			if fields[1] == "=" || fields[1] == ":" {
				cfg.ITPAt, _ = cfg_ITPAtGetter(fields[2])
			} else {
				cfg.ITPAt, _ = cfg_ITPAtGetter(fields[1])
			}
		case string(scParamsPathVar):
			if fields[1] == "=" || fields[1] == ":" {
				cfg.scParamsPath = fields[2]
			} else {
				cfg.scParamsPath = fields[1]
			}
			fmt.Printf("scParams File %v\n", cfg.scParamsPath)
			filePath, err := os.Open(cfg.scParamsPath)
			if err != nil {
				return Config{}, fmt.Errorf("Failed to open scParams file at %v: %v", cfg.scParamsPath, err)
			}
			defer filePath.Close()
			scScanner := bufio.NewScanner(filePath)
			lineCount := 0

			for scScanner.Scan() {
				line := strings.TrimSpace(scScanner.Text())
				if line == "" || strings.HasPrefix(line, "#") || strings.HasPrefix(line, "!") {
					continue
				}
				scFields := strings.Fields(line)
				Rval, _ := cfg_scParams_strconv(scFields[0])
				Zval, _ := cfg_scParams_strconv(scFields[1])
				Alpha2val, _ := cfg_scParams_strconv(scFields[2])
				cfg.ScanParams.ZEff = append(cfg.ScanParams.ZEff, Zval)
				cfg.ScanParams.Alpha2 = append(cfg.ScanParams.Alpha2, Alpha2val)
				
				if lineCount == 0 {
					cfg.ScanParams.RStart = Rval
					fmt.Printf("R starts at %f\n", Rval)
				}
				lineCount++
				cfg.ScanParams.REnd = Rval
				cfg.ScanParams.NR = lineCount
			}
		}
	}

	if err := scanner.Err(); err != nil {
		return Config{}, err
	}

	return *cfg, nil
}
