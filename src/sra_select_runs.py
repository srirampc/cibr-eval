import pandas as PD
import data_utils as DU


def main():
    abvdf = PD.read_csv("all-above1M.csv", na_filter=False)
    slotdf, randdf = DU.select_workflow_dsets(abvdf)
    slotdf.to_csv("wt-slot-select-above1M.csv", encoding="utf-8")
    randdf.to_csv("wt-rand-select-above1M.csv", encoding="utf-8")
    abvdf = PD.read_csv("all-below1M.csv", na_filter=False)
    slotdf, randdf = DU.select_workflow_dsets(abvdf)
    slotdf.to_csv("wt-slot-select-below1M.csv", encoding="utf-8")
    randdf.to_csv("wt-rand-select-below1M.csv", encoding="utf-8")


if __name__ == '__main__':
    main()
