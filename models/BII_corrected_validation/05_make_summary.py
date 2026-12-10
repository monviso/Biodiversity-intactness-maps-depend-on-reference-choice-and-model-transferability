#!/usr/bin/env python3
from __future__ import annotations
import argparse
from pathlib import Path
import pandas as pd
import yaml


def read(path):
    return pd.read_csv(path) if Path(path).exists() else pd.DataFrame()


def main():
    p=argparse.ArgumentParser();p.add_argument("--config",required=True);a=p.parse_args()
    with open(a.config) as stream:cfg=yaml.safe_load(stream)
    root=Path(cfg["project_root"]);out=root/"outputs_corrected";summary=out/"summary";summary.mkdir(parents=True,exist_ok=True)
    selected=pd.concat([read(out/"lmm/selected_configurations.csv"),read(out/"cnn/selected_configurations.csv")],ignore_index=True)
    locked=pd.concat([read(out/"lmm/locked_test_metrics.csv"),read(out/"cnn/locked_test_metrics.csv")],ignore_index=True)
    biome=pd.concat([read(out/"lmm/biome_transfer_metrics.csv"),read(out/"cnn/biome_transfer_metrics.csv")],ignore_index=True)
    screening=pd.concat([read(out/"lmm/screening_metrics.csv"),read(out/"cnn/screening_metrics.csv")],ignore_index=True)
    selected.to_csv(summary/"Table_selected_predictor_configurations.csv",index=False)
    locked.to_csv(summary/"Table_independent_locked_study_validation.csv",index=False)
    biome.to_csv(summary/"Table_leave_one_biome_out_transferability.csv",index=False)
    screening.to_csv(summary/"TableS_all_development_screening_metrics.csv",index=False)
    contribution=[]
    if not screening.empty:
        for keys,g in screening[screening.analysis.eq("DEV_MC")].groupby(["architecture","component","target_id"]):
            for family in cfg["predictors"]["families"]:
                present=g.model_config.str.split("+").apply(lambda x: family in x)
                with_family=g.loc[present,"test_R2"].dropna();without=g.loc[~present,"test_R2"].dropna()
                contribution.append(dict(architecture=keys[0],component=keys[1],target_id=keys[2],
                    predictor_family=family,median_R2_with=with_family.median(),median_R2_without=without.median(),
                    inclusion_contrast_R2=with_family.median()-without.median(),n_with=len(with_family),n_without=len(without)))
    pd.DataFrame(contribution).to_csv(summary/"Table_predictor_family_inclusion_contrasts.csv",index=False)
    diagnostic=[x for x in ["architecture","component","target_id","model_config","R2_marginal","R2_conditional","random_variance","residual_variance","ICC","train_fixed_R2","train_conditional_R2","fixed_explained_deviance","conditional_explained_deviance","singular"] if x in locked]
    locked.loc[locked.architecture.eq("LMM"),diagnostic].to_csv(summary/"Table_LMM_fit_diagnostics.csv",index=False) if diagnostic else None
    metrics=[x for x in ["n_test","test_R2","test_RMSE","test_MAE","test_bias","test_cor"] if x in locked]
    comparison=locked[["architecture","component","target_id","model_config"]+metrics].sort_values(["component","target_id","architecture"])
    comparison.to_csv(summary/"Table_compact_architecture_comparison.csv",index=False)
    checks=[]
    design=read(root/"validation_design/validation_design_summary.csv")
    checks.append({"check":"shared_split_manifest_exists","pass":(root/"validation_design/study_split_manifest.csv").exists()})
    checks.append({"check":"locked_test_present","pass":not locked.empty})
    checks.append({"check":"25_development_repetitions", "pass":screening.replicate.nunique()==int(cfg["validation"]["monte_carlo_repeats"]) if not screening.empty else False})
    checks.append({"check":"biome_uses_frozen_configurations","pass":not biome.empty and set(biome.model_config).issubset(set(selected.model_config))})
    pd.DataFrame(checks).to_csv(summary/"pipeline_integrity_checks.csv",index=False)
    design.to_csv(summary/"validation_design_summary.csv",index=False)
    (summary/"SUMMARY_COMPLETE").write_text("complete\n")
    print(pd.DataFrame(checks).to_string(index=False))


if __name__=="__main__":main()
