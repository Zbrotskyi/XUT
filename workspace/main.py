#!/usr/bin/env python3
import warnings
from pathlib import Path

warnings.filterwarnings("ignore", category=UserWarning, module="pkg_resources")


def main() -> None:
    print("====== SOFTWARE OPTIONS ======")
    print("\nChoose what to run:")
    print("  1) PARAS")
    print("  2) TTE Extraction and Similarity Identification")
    print("  3) TCT Extraction and Chemical Interaction Prediction")
    print("  4) Run Get Contacts for predicted structures ")
    choice = input("Enter 1-4: ").strip()

    if choice == "1":
        try:
            # Import inside the branch so the menu loads even if PARAS env isn't ready yet
            from utils.run_paras import run_paras
            print("=== PARAS ===")
            run_paras()
        except Exception as e:
            print(f"Faced exception {e}. Exiting.")
    elif choice == "2":
        try:
            from utils.tte_pipeline import run_tte_pipeline
            print(" ==== TTE Extraction ====\n")
            run_tte_pipeline()
        except Exception as e:
            print(f"Faced exception {e}. Exiting.")
    elif choice == "3":
        try:
            from utils.run_tct import run_tct
            print(" ==== TCT Extraction and Chemical Interaction Prediction ====\n")
            run_tct()
        except Exception as e:
            print(f"Faced exception {e}. Exiting.")
    elif choice == "4":
        print("\n==== Chemical Interaction Prediction — Get Contacts ====\n")
        print("Provide the path to a *single* prediction folder (e.g., results/.../prediction_chain0).")

        try:
            from utils.tct_contacts import run_contacts
        except Exception as e:
            print(f"✖ Could not import contacts helper: {e}")
            return

        pred_dir_in = input("Prediction folder path: ").strip().strip('"').strip("'")
        if not pred_dir_in:
            print("✖ No path provided. Exiting.")
            return

        pred_dir = Path(pred_dir_in).expanduser().resolve()
        if not pred_dir.is_dir():
            print(f"✖ Not a directory: {pred_dir}")
            return

        # Optional: sanity check
        if not pred_dir.name.startswith("prediction_chain"):
            ans = input(
                f"⚠ '{pred_dir.name}' doesn't look like a prediction_chain folder. Continue anyway? [y/N]: ").strip().lower()
            if ans not in {"y", "yes"}:
                print("Aborted.")
                return

        out_file_in = input("Output CSV file name (ENTER to use default 'contacts_merged.csv'): ").strip().strip(
            '"').strip("'")

        # If user typed a file name, put it inside the prediction folder; if empty, pass None to use the default.
        out_path = (pred_dir / out_file_in) if out_file_in else None

        try:
            print("\n[info] Running contact extraction…")
            run_contacts(pred_dir, out_path)
            final_path = (out_path if out_path is not None else (pred_dir / "contacts_merged.csv"))
            print(f"[ok] Done. CSV written to: {final_path}")
        except Exception as e:
            print(f"✖ Contact extraction failed: {e}")


    else:
        print("Invalid choice. Exiting.")


if __name__ == "__main__":
    main()
