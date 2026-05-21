package config

import (
	"bufio"
	"fmt"
	"os"
	"strconv"
	"strings"
)

type CalcMode string

const (
	ModeLab      CalcMode = "Dipole"
	ModeVelocity CalcMode = "Velocity"
	ModeKH       CalcMode = "KH"
)

type InputVars string

const (
	RFixVar   InputVars = "R_fix"
	ZEffVar   InputVars = "Z_eff"
	Alpha2Var InputVars = "alpha_2"
	ModeVar   InputVars = "Calc_mode"
)

type Config struct {
	RFix   float64
	ZEff   float64
	Alpha2 float64
	Mode   CalcMode
}

func NewConfig() *Config {
	return &Config{
		Mode: ModeLab,
	}
}

// LoadParamIn parses a simple Fortran-style parameter file with four values:
// R_fix, Z_eff, alpha^2 and Mode.
func LoadParamIn(path string) (Config, error) {
	file, err := os.Open(path)
	if err != nil {
		return Config{}, err
	}
	defer file.Close()

	scanner := bufio.NewScanner(file)
	var cfg = NewConfig()

	cfg_strconv := func(field string) (float64, error) {
		value, err := strconv.ParseFloat(field, 64)
		if err != nil {
			return 0., fmt.Errorf("Got invalid number: %v", field)
		}
		return value, err
	}

	cfg_modeGetter := func(field string) (CalcMode, error) {
		switch field {
		case "Lab", "lab":
			calcMode := ModeLab
			return calcMode, nil
		case "KH", "kh":
			calcMode := ModeKH
			return calcMode, nil
		default:
			return ModeLab, fmt.Errorf("Got %v! The supported calculation modes are %v and %v."+
				"Mode %v is run.", field, ModeLab, ModeKH, ModeLab)
		}
	}

	for scanner.Scan() {
		line := strings.TrimSpace(scanner.Text())
		if line == "" || strings.HasPrefix(line, "#") || strings.HasPrefix(line, "!") {
			continue
		}
		fields := strings.Fields(line)
		switch fields[0] {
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
		case string(ModeVar):
			if fields[1] == "=" || fields[1] == ":" {
				cfg.Mode, _ = cfg_modeGetter(fields[2])
			} else {
				cfg.Mode, _ = cfg_modeGetter(fields[2])
			}
		}
	}

	if err := scanner.Err(); err != nil {
		return Config{}, err
	}

	return *cfg, nil
}
