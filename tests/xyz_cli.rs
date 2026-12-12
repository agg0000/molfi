use std::fs;
use std::path::PathBuf;
use std::process::{Command, Output};

struct TestFiles(PathBuf);

impl Drop for TestFiles {
    fn drop(&mut self) {
        for name in [
            "unnamed.xyz",
            "group.txt",
            "features.jsonl",
            "incomplete.jsonl",
        ] {
            let _ = fs::remove_file(self.0.join(name));
        }
        let _ = fs::remove_dir(&self.0);
    }
}

#[test]
fn exports_a_nonpreset_trajectory_with_full_and_custom_symmetry() {
    let dir = std::env::temp_dir().join(format!("molfi-xyz-{}", std::process::id()));
    fs::create_dir(&dir).unwrap();
    let files = TestFiles(dir);
    let xyz = files.0.join("unnamed.xyz");
    let group = files.0.join("group.txt");
    let features = files.0.join("features.jsonl");
    fs::write(
        &xyz,
        "\u{feff}3\n\nLi 0 0 0\nF 1 0 0 extra\nF 3 0 0\n\n3\nswapped F atoms\nLi 0 0 0\nF 3 0 0\nF 1 0 0\n",
    )
    .unwrap();

    let command = || {
        let mut cmd = Command::new(env!("CARGO_BIN_EXE_molfi"));
        cmd.arg(&xyz).args(["--max-degree", "7"]);
        cmd
    };
    let read_stdout = |output: Output| {
        assert!(
            output.status.success(),
            "{}",
            String::from_utf8_lossy(&output.stderr)
        );
        String::from_utf8(output.stdout).unwrap()
    };
    let exported = read_stdout(command().args(["--output", "-"]).output().unwrap());
    assert_eq!(
        exported.lines().collect::<Vec<_>>(),
        [
            r#"{"group":"full","variable":"distance","basis":"squarefree-lex-v1","degree_counts":[2, 1, 0, 0, 0, 0, 0]}"#,
            r#"{"frame":0,"distance":[1.0, 3.0, 2.0],"fi":[4.0, 2.0, 3.0]}"#,
            r#"{"frame":1,"distance":[3.0, 1.0, 2.0],"fi":[4.0, 2.0, 3.0]}"#,
        ]
    );

    fs::write(&group, "# Exchange the two F atoms\n1 3 2\n").unwrap();
    let custom = || {
        let mut cmd = command();
        cmd.args(["--group", "custom", "--generators"]).arg(&group);
        cmd
    };
    let write_file = || custom().arg("--output").arg(&features).output().unwrap();
    assert!(read_stdout(write_file()).is_empty());
    let expected = exported.replace(r#""group":"full""#, r#""group":"custom""#);
    assert_eq!(fs::read_to_string(&features).unwrap(), expected);
    assert!(!write_file().status.success());
    assert_eq!(fs::read_to_string(&features).unwrap(), expected);

    for (generator, error) in [
        ("2 1 3", "must preserve XYZ atom labels"),
        ("1 2 2", "expected a 1-based permutation"),
    ] {
        fs::write(&group, generator).unwrap();
        let result = custom().output().unwrap();
        assert!(!result.status.success());
        assert!(String::from_utf8_lossy(&result.stderr).contains(error));
    }
    fs::write(
        &xyz,
        "3\n\nLi 0 0 0\nF 1 0 0\nF 3 0 0\n3\nreordered labels\nF 1 0 0\nLi 0 0 0\nF 3 0 0\n",
    )
    .unwrap();
    let result = command().output().unwrap();
    assert!(!result.status.success());
    assert!(
        String::from_utf8_lossy(&result.stderr).contains("frame 2: expected label Li at atom 1")
    );

    // All coordinates are finite, but the second frame's distance overflows.
    fs::write(
        &xyz,
        "2\n\nH 0 0 0\nF 1 0 0\n2\n\nH -1e308 0 0\nF 1e308 0 0\n",
    )
    .unwrap();
    let incomplete = files.0.join("incomplete.jsonl");
    let result = command().arg("--output").arg(&incomplete).output().unwrap();
    assert!(!result.status.success());
    assert!(
        String::from_utf8_lossy(&result.stderr).contains("non-finite distance or FI at frame 1")
    );
    assert!(!incomplete.exists());
}
