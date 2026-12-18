import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

from scipy.special import expit

print("=" * 65)
print("EXPLAINABLE AI AND MODEL INTERPRETATION")
print("=" * 65)


# --------------------------------------------------
# 1. Select models for interpretation
# --------------------------------------------------

explain_models = [

    "OXPHOS",
    "FAM",
    "Pathway",
    "Core8",
    "Combined",
    "Technical_QC",
    "Pathway_Technical",
    "MG_Library_Only"

]

coefficient_records = []

contribution_records = []

reconstruction_records = []


# --------------------------------------------------
# 2. Extract standardized model coefficients
# --------------------------------------------------

for model_name in explain_models:

    model = trained_models[model_name]

    columns = external_feature_sets[model_name]

    scaler = model.named_steps["scaler"]

    classifier = model.named_steps["classifier"]

    coefficients = classifier.coef_[0]

    intercept = float(
        classifier.intercept_[0]
    )

    assert len(coefficients) == len(columns)

    for feature, coefficient in zip(

        columns,

        coefficients

    ):

        coefficient_records.append({

            "Model": model_name,

            "Feature": feature,

            "Standardized_coefficient":
                coefficient,

            "Absolute_coefficient":
                abs(coefficient),

            "Odds_ratio_per_SD":
                np.exp(coefficient),

            "Intercept": intercept,

            "Direction": (
                "Toward_CA"
                if coefficient > 0
                else "Toward_Control"
                if coefficient < 0
                else "Neutral"
            )

        })


    # ----------------------------------------------
    # 3. Donor-level additive explanations
    # ----------------------------------------------

    for cohort_name, cohort_data in [

        ("Discovery", ml_discovery),

        ("Validation", ml_validation)

    ]:

        X = cohort_data[
            columns
        ].to_numpy(dtype=float)

        X_scaled = scaler.transform(X)

        contributions = (
            X_scaled * coefficients
        )

        reconstructed_logits = (

            intercept

            + contributions.sum(axis=1)

        )

        reconstructed_probabilities = expit(
            reconstructed_logits
        )

        original_probabilities = (

            model.predict_proba(X)[:, 1]

        )

        max_difference = np.max(

            np.abs(

                reconstructed_probabilities

                - original_probabilities

            )

        )

        assert np.allclose(

            reconstructed_probabilities,

            original_probabilities,

            atol=1e-10

        )

        reconstruction_records.append({

            "Model": model_name,

            "Cohort": cohort_name,

            "Donors": len(cohort_data),

            "Maximum_probability_difference":
                max_difference,

            "PASS": max_difference < 1e-10

        })

        for i, donor in enumerate(

            cohort_data.index

        ):

            for j, feature in enumerate(columns):

                contribution_records.append({

                    "Model": model_name,

                    "Cohort": cohort_name,

                    "Donor": donor,

                    "True_group":
                        cohort_data.iloc[i]["Group"],

                    "Feature": feature,

                    "Raw_feature_value":
                        X[i, j],

                    "Standardized_feature_value":
                        X_scaled[i, j],

                    "Coefficient":
                        coefficients[j],

                    "Log_odds_contribution":
                        contributions[i, j],

                    "Absolute_contribution":
                        abs(contributions[i, j]),

                    "Intercept": intercept,

                    "CA_probability":
                        original_probabilities[i]

                })


# --------------------------------------------------
# 4. Coefficient summary
# --------------------------------------------------

coefficient_df = pd.DataFrame(
    coefficient_records
)

contribution_df = pd.DataFrame(
    contribution_records
)

reconstruction_df = pd.DataFrame(
    reconstruction_records
)

print("\nSTANDARDIZED MODEL COEFFICIENTS")

for model_name in explain_models:

    print("\nMODEL:", model_name)

    subset = coefficient_df.loc[

        coefficient_df["Model"] == model_name

    ].sort_values(

        "Absolute_coefficient",

        ascending=False

    )

    display(subset.round(4))


# --------------------------------------------------
# 5. Global contribution importance
# --------------------------------------------------

global_importance = (

    contribution_df

    .groupby(

        ["Model", "Cohort", "Feature"],

        as_index=False

    )

    .agg(

        Mean_absolute_contribution=(
            "Absolute_contribution",
            "mean"
        ),

        Mean_signed_contribution=(
            "Log_odds_contribution",
            "mean"
        )

    )

)

global_importance["Relative_importance"] = (

    global_importance[
        "Mean_absolute_contribution"
    ]

    /

    global_importance.groupby(

        ["Model", "Cohort"]

    )["Mean_absolute_contribution"].transform(
        "sum"
    )

)

print("\nCORE-8 GLOBAL FEATURE IMPORTANCE")

display(

    global_importance.loc[

        global_importance["Model"] == "Core8"

    ].sort_values(

        ["Cohort", "Relative_importance"],

        ascending=[True, False]

    ).round(4)

)

print("\nPATHWAY + TECHNICAL GLOBAL IMPORTANCE")

display(

    global_importance.loc[

        global_importance["Model"]
        == "Pathway_Technical"

    ].sort_values(

        ["Cohort", "Relative_importance"],

        ascending=[True, False]

    ).round(4)

)


# --------------------------------------------------
# 6. Plot standardized coefficients
# --------------------------------------------------

plot_models = [

    "Pathway",
    "Core8",
    "Combined",
    "Pathway_Technical"

]

for model_name in plot_models:

    subset = coefficient_df.loc[

        coefficient_df["Model"] == model_name

    ].sort_values(

        "Standardized_coefficient"

    )

    colors = [

        "indianred" if value > 0

        else "steelblue"

        for value in subset[
            "Standardized_coefficient"
        ]

    ]

    fig, ax = plt.subplots(

        figsize=(9, 6)

    )

    ax.barh(

        subset["Feature"],

        subset["Standardized_coefficient"],

        color=colors

    )

    ax.axvline(

        0,

        color="black",

        linewidth=1

    )

    ax.set_xlabel(
        "Standardized logistic coefficient"
    )

    ax.set_title(
        f"{model_name}: Model coefficients"
    )

    plt.tight_layout()

    fig.savefig(

        figures_dir
        / f"XAI_{model_name}_Coefficients.png",

        dpi=300,

        bbox_inches="tight"

    )

    fig.savefig(

        figures_dir
        / f"XAI_{model_name}_Coefficients.pdf",

        bbox_inches="tight"

    )

    plt.show()

    plt.close(fig)


# --------------------------------------------------
# 7. External donor contribution heatmaps
# --------------------------------------------------

for model_name in [

    "Core8",

    "Pathway_Technical"

]:

    subset = contribution_df.loc[

        (contribution_df["Model"] == model_name)

        &

        (contribution_df["Cohort"] == "Validation")

    ]

    heatmap_matrix = (

        subset.pivot(

            index="Donor",

            columns="Feature",

            values="Log_odds_contribution"

        )

        .reindex(ml_validation.index)

        .reindex(

            columns=external_feature_sets[
                model_name
            ]

        )

    )

    heatmap_matrix.index = [

        f"{donor} ({ml_validation.loc[donor, 'Group']})"

        for donor in heatmap_matrix.index

    ]

    fig, ax = plt.subplots(

        figsize=(12, 6)

    )

    sns.heatmap(

        heatmap_matrix,

        annot=True,

        fmt=".2f",

        cmap="coolwarm",

        center=0,

        linewidths=0.5,

        ax=ax

    )

    ax.set_title(

        f"{model_name}: External donor explanations"

    )

    ax.set_xlabel("Model features")

    ax.set_ylabel("External donors")

    plt.tight_layout()

    fig.savefig(

        figures_dir
        / f"XAI_{model_name}_External_Heatmap.png",

        dpi=300,

        bbox_inches="tight"

    )

    fig.savefig(

        figures_dir
        / f"XAI_{model_name}_External_Heatmap.pdf",

        bbox_inches="tight"

    )

    plt.show()

    plt.close(fig)


# --------------------------------------------------
# 8. Explain important misclassified donors
# --------------------------------------------------

print("\nSELECTED EXTERNAL DONOR EXPLANATIONS")

selected_donors = [

    "09_067",

    "12_002",

    "12_078"

]

for donor in selected_donors:

    for model_name in [

        "Core8",

        "Pathway_Technical"

    ]:

        print("\nDonor:", donor)

        print("Model:", model_name)

        subset = contribution_df.loc[

            (contribution_df["Donor"] == donor)

            &

            (contribution_df["Model"] == model_name)

            &

            (contribution_df["Cohort"] == "Validation")

        ].sort_values(

            "Absolute_contribution",

            ascending=False

        )

        display(

            subset[[

                "True_group",

                "Feature",

                "Raw_feature_value",

                "Coefficient",

                "Log_odds_contribution",

                "CA_probability"

            ]].round(4)

        )


# --------------------------------------------------
# 9. Coefficient stability across LOOCV folds
# --------------------------------------------------

stability_records = []

for model_name in explain_models:

    columns = external_feature_sets[
        model_name
    ]

    X = ml_discovery[
        columns
    ].to_numpy(dtype=float)

    y = ml_discovery[
        "Target"
    ].to_numpy(dtype=int)

    for train_idx, test_idx in LeaveOneOut().split(X):

        fold_model = build_baseline_model(
            model_name
        )

        fold_model.fit(

            X[train_idx],

            y[train_idx]

        )

        fold_coefficients = (

            fold_model.named_steps[
                "classifier"
            ].coef_[0]

        )

        excluded_donor = ml_discovery.index[
            test_idx[0]
        ]

        for feature, coefficient in zip(

            columns,

            fold_coefficients

        ):

            stability_records.append({

                "Model": model_name,

                "Excluded_donor":
                    excluded_donor,

                "Feature": feature,

                "Coefficient":
                    coefficient

            })


stability_df = pd.DataFrame(
    stability_records
)

stability_summary = (

    stability_df

    .groupby(

        ["Model", "Feature"],

        as_index=False

    )

    .agg(

        Mean_coefficient=(
            "Coefficient", "mean"
        ),

        SD_coefficient=(
            "Coefficient", "std"
        ),

        Minimum_coefficient=(
            "Coefficient", "min"
        ),

        Maximum_coefficient=(
            "Coefficient", "max"
        ),

        Positive_folds=(

            "Coefficient",

            lambda x: int((x > 0).sum())

        ),

        Negative_folds=(

            "Coefficient",

            lambda x: int((x < 0).sum())

        )

    )

)

stability_summary["Sign_consistency"] = (

    stability_summary[[

        "Positive_folds",

        "Negative_folds"

    ]].max(axis=1)

    / len(ml_discovery)

)

print("\nCORE-8 COEFFICIENT STABILITY")

display(

    stability_summary.loc[

        stability_summary["Model"] == "Core8"

    ].round(4)

)


# --------------------------------------------------
# 10. Save XAI results
# --------------------------------------------------

xai_dir = (

    PROJECT_DIR

    / "machine_learning"

    / "results"

    / "explainable_ai"

)

xai_dir.mkdir(

    parents=True,

    exist_ok=True

)

outputs = {

    "XAI_Model_Coefficients.csv":
        coefficient_df,

    "XAI_Donor_Contributions.csv":
        contribution_df,

    "XAI_Global_Feature_Importance.csv":
        global_importance,

    "XAI_Reconstruction_Audit.csv":
        reconstruction_df,

    "XAI_LOOCV_Coefficients.csv":
        stability_df,

    "XAI_Coefficient_Stability.csv":
        stability_summary

}

for filename, dataframe in outputs.items():

    dataframe.to_csv(

        xai_dir / filename,

        index=False

    )

    print("Saved:", filename)


# --------------------------------------------------
# 11. Final audit
# --------------------------------------------------

assert reconstruction_df["PASS"].all()

assert np.isfinite(

    contribution_df[
        "Log_odds_contribution"
    ]

).all()

print("\nPROBABILITY RECONSTRUCTION AUDIT")

display(reconstruction_df)

print("\n" + "=" * 65)
print("FINAL EXPLAINABLE AI SUMMARY")
print("=" * 65)

print("Models explained:", len(explain_models))

print("Coefficient records:", len(coefficient_df))

print("Contribution records:", len(contribution_df))

print("Stability records:", len(stability_df))

print(

    "Reconstruction tests passed:",

    reconstruction_df["PASS"].sum(),

    "/",

    len(reconstruction_df)

)

print(

    "Maximum reconstruction error:",

    reconstruction_df[
        "Maximum_probability_difference"
    ].max()

)

print("XAI result files:", len(outputs))

print("External cohort used for fitting: NO")

print("\nEXPLAINABLE AI COMPLETED")