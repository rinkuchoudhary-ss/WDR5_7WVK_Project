#Installation

#pip install numpy pandas scikit-learn matplotlib imbalanced-learn
#python perform_combined.py \
#  --tool ADV ADV_active_screened.csv ADV_decoys_screened.csv "First Affinity" -8.0 lower \
#  --tool PLANTS PLANTS_active_sorted_ligandRanking.csv PLANTS_decoys_sorted_ligandRanking.csv TOTAL_SCORE -100 lower \
#  --tool SilicoDock SilicoDock_Active_merged_scoring_report.csv SilicoDock_Inactive_merged_scoring_report.csv top1_score 7.0 higher \
#  --output metrics.txt

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from sklearn.metrics import roc_auc_score, roc_curve, precision_recall_curve, auc
from imblearn.over_sampling import SMOTE
import argparse

# Set Times New Roman globally
plt.rcParams['font.family'] = 'Times New Roman'
plt.rcParams['font.size'] = 14


def read_scores_from_csv(file_path, score_column):
    data = pd.read_csv(file_path)
    scores = data[score_column].values
    return np.array(scores, dtype=float)


def calculate_metrics(active_scores, decoy_scores, threshold):
    # Apply the threshold to classify true positives (actives) and false positives (decoys)
    tp = np.sum(active_scores <= threshold)  # True Positives (actives)
    tn = np.sum(decoy_scores > threshold)    # True Negatives (decoys)
    fp = np.sum(decoy_scores <= threshold)   # False Positives (decoys)
    fn = np.sum(active_scores > threshold)   # False Negatives (actives)

    # Calculate Sensitivity (Recall) and Specificity
    sensitivity = tp / (tp + fn + 0.0001)  # To avoid division by zero
    specificity = 1.0 - (fp / (tn + fp + 0.0001))  # To avoid division by zero
    accuracy = (tp + tn) / (tp + tn + fp + fn)

    # Calculate ROC AUC and PR AUC
    all_scores = np.concatenate([active_scores, decoy_scores])
    labels = np.concatenate([np.ones(len(active_scores)), np.zeros(len(decoy_scores))])
    roc_auc = roc_auc_score(labels, -all_scores)  # Multiply by -1 to align with lower scores being better
    precision, recall, _ = precision_recall_curve(labels, -all_scores)
    pr_auc = auc(recall, precision)

    # Calculate Confusion Matrix
    cm = np.array([[tn, fp], [fn, tp]])

    return roc_auc, pr_auc, sensitivity, specificity, accuracy, cm


def balance_dataset(X, y):
    smote = SMOTE(random_state=42)
    X_resampled, y_resampled = smote.fit_resample(X.reshape(-1, 1), y)
    return X_resampled.ravel(), y_resampled


def plot_combined_roc_curves(roc_data, output_path):
    """roc_data: list of (name, fpr, tpr, roc_auc) tuples, one per tool."""
    plt.figure(figsize=(7, 6))
    colors = plt.cm.tab10.colors
    for i, (name, fpr, tpr, roc_auc) in enumerate(roc_data):
        plt.plot(fpr, tpr, lw=2, color=colors[i % len(colors)],
                  label='{} (AUC = {:.2f})'.format(name, roc_auc))
    plt.plot([0, 1], [0, 1], color='navy', lw=2, linestyle='--')
    plt.xlim([0.0, 1.0])
    plt.ylim([0.0, 1.05])
    plt.xlabel('False Positive Rate')
    plt.ylabel('True Positive Rate')
    plt.title('Receiver Operating Characteristic (ROC)')
    plt.legend(loc="lower right")
    plt.tight_layout()
    plt.savefig(output_path, dpi=300)
    plt.close()


def plot_combined_pr_curves(pr_data, output_path):
    """pr_data: list of (name, recall, precision, pr_auc) tuples, one per tool."""
    plt.figure(figsize=(7, 6))
    colors = plt.cm.tab10.colors
    for i, (name, recall, precision, pr_auc) in enumerate(pr_data):
        plt.step(recall, precision, lw=2, color=colors[i % len(colors)], where='post',
                  label='{} (AUC = {:.2f})'.format(name, pr_auc))
    plt.xlabel('Recall')
    plt.ylabel('Precision')
    plt.ylim([0.0, 1.05])
    plt.xlim([0.0, 1.0])
    plt.title('Precision-Recall Curve')
    plt.legend(loc="upper right")
    plt.tight_layout()
    plt.savefig(output_path, dpi=300)
    plt.close()


def process_tool(name, actives_path, decoys_path, column, threshold, higher_is_better, output_f):
    """Compute metrics for a single tool and return data needed for the combined plots.

    higher_is_better: True if a HIGHER raw score means a better pose (e.g. SilicoDock).
        False if a LOWER raw score means a better pose (e.g. Vina/ADV affinity, PLANTS
        TOTAL_SCORE). All downstream logic (calculate_metrics, ROC/PR curves) assumes
        "lower = better", so when higher_is_better is True we flip the sign of the
        scores (and threshold) right after reading them to normalize onto that
        convention. Getting this flag wrong silently inverts the ROC/PR AUC (you'll
        see something close to 1 - true_AUC), which is exactly what was happening to
        SilicoDock before this fix.
    """
    active_scores = read_scores_from_csv(actives_path, column)
    decoy_scores = read_scores_from_csv(decoys_path, column)

    if higher_is_better:
        active_scores = -active_scores
        decoy_scores = -decoy_scores
        threshold = -threshold

    roc_auc, pr_auc, sensitivity, specificity, accuracy, cm = calculate_metrics(
        active_scores, decoy_scores, threshold)

    labels = np.concatenate([np.ones(len(active_scores)), np.zeros(len(decoy_scores))])
    all_scores = np.concatenate([active_scores, decoy_scores])
    fpr, tpr, _ = roc_curve(labels, -all_scores)
    precision, recall, _ = precision_recall_curve(labels, -all_scores)

    output_f.write("\n{}\n".format('=' * 60))
    output_f.write("{} - Original Dataset Metrics\n".format(name))
    output_f.write("{}\n".format('=' * 60))
    output_f.write("Threshold: {}\n".format(threshold))
    output_f.write("Accuracy: {:.4f}\n".format(accuracy))
    output_f.write("ROC AUC: {:.4f}\n".format(roc_auc))
    output_f.write("PR AUC: {:.4f}\n".format(pr_auc))
    output_f.write("Sensitivity (Recall): {:.4f}\n".format(sensitivity))
    output_f.write("Specificity: {:.4f}\n".format(specificity))
    output_f.write("\nConfusion Matrix:\n")
    output_f.write(str(cm) + "\n")

    # Balance the dataset and calculate metrics for balanced dataset
    X = np.concatenate([active_scores, decoy_scores])
    y = np.concatenate([np.ones(len(active_scores)), np.zeros(len(decoy_scores))])
    X_resampled, y_resampled = balance_dataset(X, y)
    roc_auc_b, pr_auc_b, sens_b, spec_b, acc_b, cm_b = calculate_metrics(
        X_resampled[y_resampled == 1], X_resampled[y_resampled == 0], threshold)

    output_f.write("\n{} - Balanced Dataset Metrics\n".format(name))
    output_f.write("Accuracy: {:.4f}\n".format(acc_b))
    output_f.write("ROC AUC: {:.4f}\n".format(roc_auc_b))
    output_f.write("PR AUC: {:.4f}\n".format(pr_auc_b))
    output_f.write("Sensitivity (Recall): {:.4f}\n".format(sens_b))
    output_f.write("Specificity: {:.4f}\n".format(spec_b))
    output_f.write("\nConfusion Matrix (Balanced Dataset):\n")
    output_f.write(str(cm_b) + "\n")

    print("\n{}".format(name))
    print("  Accuracy:", accuracy, "| ROC AUC:", roc_auc, "| PR AUC:", pr_auc)
    print("  Sensitivity:", sensitivity, "| Specificity:", specificity)
    print("  Confusion Matrix:\n", cm)

    return (name, fpr, tpr, roc_auc), (name, recall, precision, pr_auc)


def main():
    parser = argparse.ArgumentParser(
        description='Calculate and compare metrics for active/decoy molecules across one or more docking tools, '
                    'overlaying each tool as a separate line on combined ROC and PR curves.')
    parser.add_argument('--tool', action='append', nargs=6,
                         metavar=('NAME', 'ACTIVES_CSV', 'DECOYS_CSV', 'COLUMN', 'THRESHOLD', 'DIRECTION'),
                         required=True,
                         help='Define one tool/prefix to include: name (used as the legend label), path to its '
                              'actives CSV, path to its decoys CSV, the score column name, the classification '
                              'threshold, and DIRECTION which must be either "lower" (a lower raw score = a '
                              'better pose, e.g. Vina/ADV affinity or PLANTS TOTAL_SCORE) or "higher" (a higher '
                              'raw score = a better pose, e.g. SilicoDock). Repeat --tool once per tool to '
                              'overlay multiple lines, e.g. '
                              '--tool ADV ADV_active_screened.csv ADV_decoys_screened.csv "First Affinity" -8.0 lower '
                              '--tool PLANTS PLANTS_active_sorted_ligandRanking.csv PLANTS_decoys_sorted_ligandRanking.csv TOTAL_SCORE -100 lower '
                              '--tool SilicoDock SilicoDock_Active_merged_scoring_report.csv SilicoDock_Inactive_merged_scoring_report.csv top1_score 7.0 higher')
    parser.add_argument('--output', type=str, default='metrics.txt', help='Path to the output metrics text file.')
    parser.add_argument('--roc_output', type=str, default='roc_auc_curve.png',
                         help='Path to save the combined ROC curve image.')
    parser.add_argument('--pr_output', type=str, default='precision_recall_curve.png',
                         help='Path to save the combined Precision-Recall curve image.')
    args = parser.parse_args()

    roc_data = []
    pr_data = []

    with open(args.output, 'w') as f:
        for name, actives_path, decoys_path, column, threshold_str, direction in args.tool:
            threshold = float(threshold_str)
            direction = direction.strip().lower()
            if direction not in ('lower', 'higher'):
                raise ValueError('DIRECTION must be "lower" or "higher", got: {}'.format(direction))
            higher_is_better = (direction == 'higher')
            roc_entry, pr_entry = process_tool(name, actives_path, decoys_path, column, threshold,
                                                higher_is_better, f)
            roc_data.append(roc_entry)
            pr_data.append(pr_entry)

    plot_combined_roc_curves(roc_data, args.roc_output)
    plot_combined_pr_curves(pr_data, args.pr_output)

    print("\nSaved combined ROC curve to {}".format(args.roc_output))
    print("Saved combined Precision-Recall curve to {}".format(args.pr_output))
    print("Saved metrics to {}".format(args.output))


if __name__ == '__main__':
    main()
