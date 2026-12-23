Submit-block ::= {
  contact {
    contact {
      name name {
        last "Validation",
        first "Local"
      },
      affil std {
        affil "Local validation",
        div "QC",
        city "Shanghai",
        country "China",
        street "NA",
        email "qc@example.com"
      }
    }
  },
  cit {
    authors {
      names std {
        {
          name name {
            last "Validation",
            first "Local"
          }
        }
      },
      affil std {
        affil "Local validation",
        div "QC",
        city "Shanghai",
        country "China",
        street "NA"
      }
    }
  },
  subtype new
}
Seqdesc ::= pub {
  pub {
    gen {
      cit "unpublished",
      authors {
        names std {
          {
            name name {
              last "Validation",
              first "Local"
            }
          }
        }
      },
      title "Local table2asn validation"
    }
  }
}
Seqdesc ::= user {
  type str "Submission",
  data {
    {
      label str "AdditionalComment",
      data str "ALT EMAIL:qc@example.com"
    }
  }
}
Seqdesc ::= user {
  type str "Submission",
  data {
    {
      label str "Submission Title",
      data str "Local table2asn validation of soybean genome"
    }
  }
}
